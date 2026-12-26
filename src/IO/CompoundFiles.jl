"""
    CompoundFiles

Read-only access to Microsoft Compound File Binary files (also known as OLE2 or Structured
Storage files, for example Shimadzu `.qgd` files), implemented in Julia from Microsoft's
published specification [MS-CFB].

```julia
cf = CompoundFile("run.qgd")
streams(cf)                                       # paths of all streams
hasstream(cf, ["GCMS Raw Data", "MS Raw Data"])
bytes = readstream(cf, ["GCMS Raw Data", "MS Raw Data"])
```

Stream and storage names are matched without regard to case. Versions 3 (512-byte sectors)
and 4 (4096-byte sectors) are supported, including the mini stream and DIFAT sectors.
Invalid, cyclic, or too-short sector chains raise a `FileCorruptionError`; files that are
not compound files or use an unsupported version raise a `FileFormatError`.
"""
module CompoundFiles

# ─────────────────────────────────────────────────────────────────────────────
# Imports, Dependencies, and Public Interface
# ─────────────────────────────────────────────────────────────────────────────

import ..InputOutput: FileCorruptionError, FileFormatError

export CompoundFile, isolefile, streams, hasstream, readstream

# ─────────────────────────────────────────────────────────────────────────────
# Format Constants and Byte Helpers
# ─────────────────────────────────────────────────────────────────────────────

const MAGIC = (0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1)
const MAXREGSECT = 0xfffffffa  # largest regular sector number
const ENDOFCHAIN = 0xfffffffe
const FREESECT = 0xffffffff
const NOSTREAM = 0xffffffff    # no sibling or child in the directory tree

const STORAGE = 0x01
const STREAM = 0x02
const ROOT = 0x05

# Little-endian integers at zero-based byte offset `o`
u16(b, o) = UInt16(b[o+1]) | UInt16(b[o+2]) << 8
u32(b, o) = UInt32(u16(b, o)) | UInt32(u16(b, o + 2)) << 16
u64(b, o) = UInt64(u32(b, o)) | UInt64(u32(b, o + 4)) << 32

corrupt(msg) = throw(FileCorruptionError("compound file: " * msg))

# ─────────────────────────────────────────────────────────────────────────────
# File Structure
# ─────────────────────────────────────────────────────────────────────────────

"""
    isolefile(path::AbstractString) -> Bool

Return `true` if `path` is a file that starts with the compound-file signature.
"""
function isolefile(path::AbstractString)
    isfile(path) || return false
    head = open(io -> read(io, 8), path)
    length(head) == 8 && Tuple(head) == MAGIC
end

struct Entry
    name::String
    kind::UInt8    # STORAGE, STREAM, ROOT, or 0 for an unused entry
    left::UInt32
    right::UInt32
    child::UInt32
    start::UInt32  # first sector (or mini sector) of a stream
    size::Int
end

"""
    CompoundFile(path::AbstractString)

Read the header, sector allocation tables, and directory of the compound file at `path`.
The stream contents are read on demand by [`readstream`](@ref); no file handle is kept
open between calls.

Throws a `FileFormatError` if `path` is not a compound file of version 3 or 4, and a
`FileCorruptionError` if its allocation tables or directory are inconsistent.
"""
struct CompoundFile
    path::String
    version::Int
    sectorsize::Int
    minisize::Int
    cutoff::Int               # streams smaller than this live in the mini stream
    nsectors::Int             # sectors present in the file (after the header)
    fat::Vector{UInt32}
    minifat::Vector{UInt32}
    entries::Vector{Entry}
end

# Sector `s` starts after the header, which occupies the first sector-sized block
sectoroffset(sectorsize, s) = (Int(s) + 1) * sectorsize

# Read `sectors` into one buffer, reading runs of consecutive sectors at once. The last
# sector of a file may be cut short, since some writers do not pad it; the first `need`
# bytes of the buffer must lie within the file.
function readsectors(io, sectorsize, sectors; need=sectorsize * length(sectors))
    out = zeros(UInt8, sectorsize * length(sectors))
    filesize = stat(io).size
    available = length(out)
    i = 1
    while i ≤ length(sectors)
        j = i
        while j < length(sectors) && sectors[j+1] == sectors[j] + 1
            j += 1
        end
        offset = sectoroffset(sectorsize, sectors[i])
        n = (j - i + 1) * sectorsize
        k = clamp(filesize - offset, 0, n)
        k < n && (available = min(available, (i - 1) * sectorsize + k))
        seek(io, offset)
        GC.@preserve out unsafe_read(io, pointer(out, (i - 1) * sectorsize + 1), k)
        i = j + 1
    end
    available ≥ need || corrupt("data beyond the end of the file (truncated?)")
    out
end

# Follow the sector chain from `start` in `table` until ENDOFCHAIN, or for exactly `need`
# sectors if given. Sectors must be valid table indices below `nvalid` and not repeat.
function chain(table, start, nvalid; need=nothing, what="chain")
    out = UInt32[]
    s = UInt32(start)
    seen = falses(length(table))
    while s != ENDOFCHAIN && (isnothing(need) || length(out) < need)
        s ≤ MAXREGSECT && s < length(table) || corrupt("invalid sector $(repr(s)) in the $what")
        s < nvalid ||
            corrupt("sector $s of the $what lies beyond the end of the file (truncated?)")
        seen[s+1] && corrupt("cyclic $what")
        seen[s+1] = true
        push!(out, s)
        s = table[s+1]
    end
    isnothing(need) || length(out) == need || corrupt("$what shorter than its size")
    out
end

function CompoundFile(path::AbstractString)
    open(path) do io
        filesize = stat(io).size
        h = read(io, 512)
        length(h) == 512 && Tuple(h[1:8]) == MAGIC ||
            throw(FileFormatError("not a compound (OLE2) file: $path"))
        u16(h, 28) == 0xfffe ||
            throw(FileFormatError("compound file: invalid byte order mark in $path"))
        version = Int(u16(h, 26))
        shift, minishift = Int(u16(h, 30)), Int(u16(h, 32))
        version in (3, 4) && shift == (version == 3 ? 9 : 12) && minishift == 6 ||
            throw(FileFormatError("compound file: unsupported version $version " *
                "(sector shift $shift, mini sector shift $minishift) in $path"))
        S = 1 << shift
        nsectors = max(0, cld(filesize - S, S))

        # DIFAT: 109 FAT sector numbers in the header, then a chain of DIFAT sectors
        nfat = Int(u32(h, 44))
        difat = [u32(h, 76 + 4k) for k in 0:108]
        next, ndifat = u32(h, 68), Int(u32(h, 72))
        visited = Set{UInt32}()
        while next != ENDOFCHAIN && next != FREESECT && length(visited) < ndifat
            next < nsectors && !(next in visited) || corrupt("invalid DIFAT chain")
            push!(visited, next)
            d = readsectors(io, S, [next])
            append!(difat, [u32(d, 4k) for k in 0:(S÷4-2)])
            next = u32(d, S - 4)
        end
        length(difat) ≥ nfat || corrupt("DIFAT lists fewer than $nfat FAT sectors")
        fatsectors = difat[1:nfat]
        all(<(nsectors), fatsectors) || corrupt("FAT sector beyond the end of the file")
        f = readsectors(io, S, fatsectors)
        fat = [u32(f, 4k) for k in 0:(length(f)÷4-1)]
        nvalid = min(length(fat), nsectors)

        # Directory: 128-byte entries with UTF-16 names
        d = readsectors(io, S, chain(fat, u32(h, 48), nvalid; what="directory chain"))
        entries = map(0:(length(d)÷128-1)) do k
            o = 128k
            n = min(Int(u16(d, o + 64)), 64) ÷ 2 - 1  # name length without terminator
            units = UInt16[u16(d, o + 2i) for i in 0:(n-1)]
            # version 3 files may hold garbage in the upper 32 bits of the size
            size = version == 3 ? Int(u32(d, o + 120)) : Int(u64(d, o + 120))
            Entry(transcode(String, units), d[o+67], u32(d, o + 68), u32(d, o + 72),
                u32(d, o + 76), u32(d, o + 116), size)
        end
        !isempty(entries) && first(entries).kind == ROOT ||
            corrupt("first directory entry is not the root")

        # Mini FAT
        nminifat = Int(u32(h, 64))
        m = nminifat == 0 ? UInt8[] : readsectors(io, S,
            chain(fat, u32(h, 60), nvalid; need=nminifat, what="mini FAT chain"))
        minifat = [u32(m, 4k) for k in 0:(length(m)÷4-1)]

        CompoundFile(String(path), version, S, 1 << minishift, Int(u32(h, 56)), nvalid,
            fat, minifat, entries)
    end
end

Base.show(io::IO, cf::CompoundFile) = print(io, "CompoundFile(", repr(cf.path),
    ", version ", cf.version, ", ", count(e -> e.kind == STREAM, cf.entries), " streams)")

# ─────────────────────────────────────────────────────────────────────────────
# Directory Lookup
# ─────────────────────────────────────────────────────────────────────────────

# Zero-based ids of the children of entry `k`: the whole sibling tree below its child.
function children(cf::CompoundFile, k)
    out = Int[]
    seen = falses(length(cf.entries))
    stack = [cf.entries[k+1].child]
    while !isempty(stack)
        s = pop!(stack)
        s == NOSTREAM && continue
        s < length(cf.entries) && !seen[s+1] || corrupt("invalid directory tree")
        seen[s+1] = true
        push!(out, Int(s))
        push!(stack, cf.entries[s+1].left, cf.entries[s+1].right)
    end
    out
end

# Zero-based id of the entry at `path`, or `nothing`
function find(cf::CompoundFile, path)
    k = 0
    for name in path
        kids = children(cf, k)
        hit = findfirst(c -> lowercase(cf.entries[c+1].name) == lowercase(name), kids)
        isnothing(hit) && return nothing
        k = kids[hit]
    end
    k
end

topath(path::AbstractString) = String.(split(path, '/'))
topath(path) = String.(collect(path))

"""
    hasstream(cf::CompoundFile, path) -> Bool

Return `true` if the stream `path` exists. `path` is a vector of storage and stream names,
or a single string with names separated by `/`.
"""
function hasstream(cf::CompoundFile, path)
    k = find(cf, topath(path))
    !isnothing(k) && cf.entries[k+1].kind == STREAM
end

"""
    streams(cf::CompoundFile) -> Vector{Vector{String}}

Return the paths of all streams, depth first and sorted by name within each storage.
"""
function streams(cf::CompoundFile)
    out = Vector{String}[]
    walk(k, prefix) = for c in sort(children(cf, k); by=c -> cf.entries[c+1].name)
        e = cf.entries[c+1]
        e.kind == STREAM && push!(out, [prefix; e.name])
        e.kind == STORAGE && walk(c, [prefix; e.name])
    end
    walk(0, String[])
    out
end

# ─────────────────────────────────────────────────────────────────────────────
# Stream Contents
# ─────────────────────────────────────────────────────────────────────────────

"""
    readstream(cf::CompoundFile, path) -> Vector{UInt8}

Return the contents of the stream `path`, given as a vector of storage and stream names or
as a single string with names separated by `/`.

Throws a `FileFormatError` if the stream does not exist and a `FileCorruptionError` if its
sector chain is invalid or extends beyond the end of the file.
"""
function readstream(cf::CompoundFile, path)
    p = topath(path)
    k = find(cf, p)
    (isnothing(k) || cf.entries[k+1].kind != STREAM) &&
        throw(FileFormatError("compound file $(cf.path) has no stream $(join(p, '/'))"))
    e = cf.entries[k+1]
    e.size == 0 && return UInt8[]
    S = cf.sectorsize
    open(cf.path) do io
        if e.size < cf.cutoff
            out = readministream(io, cf, e)
        else
            sectors = chain(cf.fat, e.start, cf.nsectors; need=cld(e.size, S),
                what="stream chain")
            out = readsectors(io, S, sectors; need=e.size)
        end
        resize!(out, e.size)
    end
end

# Streams below the cutoff are stored in mini sectors inside the root entry's stream.
function readministream(io, cf::CompoundFile, e::Entry)
    S, M = cf.sectorsize, cf.minisize
    root = cf.entries[1]
    minis = chain(cf.minifat, e.start, length(cf.minifat); need=cld(e.size, M),
        what="mini stream chain")
    container = chain(cf.fat, root.start, cf.nsectors; need=cld(root.size, S),
        what="mini stream container")
    filesize = stat(io).size
    out = zeros(UInt8, length(minis) * M)
    for (i, s) in enumerate(minis)
        o = Int(s) * M  # offset within the mini stream
        o + M ≤ length(container) * S || corrupt("mini sector $s beyond the mini stream")
        offset = sectoroffset(S, container[o÷S+1]) + o % S
        n = min(M, e.size - (i - 1) * M)
        offset + n ≤ filesize || corrupt("data beyond the end of the file (truncated?)")
        seek(io, offset)
        GC.@preserve out unsafe_read(io, pointer(out, (i - 1) * M + 1), n)
    end
    out
end

end  # module
