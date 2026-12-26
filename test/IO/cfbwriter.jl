# Minimal compound-file (MS-CFB) writer for the CompoundFiles tests. Streams are given as
# `path => bytes`; storages are created from the paths. Sector layout:
# [FAT][DIFAT][directory][mini FAT][mini stream][regular streams], so the last sector of
# the file holds the end of the last regular stream (or of the mini stream if there is no
# regular stream).

mutable struct Node
    name::String
    kind::UInt8  # 1 storage, 2 stream, 5 root
    kids::Vector{Int}
    data::Vector{UInt8}
    left::UInt32
    right::UInt32
    child::UInt32
    start::UInt32
    size::Int
end
Node(name, kind, data=UInt8[]) = Node(name, kind, Int[], data, 0xffffffff, 0xffffffff, 0xffffffff, 0xfffffffe, length(data))

poke!(b, o, x, n) = for k in 0:n-1; b[o+k+1] = (x >> (8k)) & 0xff; end

"""
    writecfb(path, streams; version=3, garbagehigh=false)

`streams`: vector of `path => bytes`. `garbagehigh`: in version 3, write 0xffffffff into
the (to be ignored) upper 32 bits of the stream sizes.
"""
function writecfb(path, streams; version=3, garbagehigh=false)
    S, M, cutoff = version == 3 ? 512 : 4096, 64, 4096
    nodes = [Node("Root Entry", 0x05)]
    for (p, data) in streams
        parent = 1
        for (i, name) in enumerate(p)
            k = findfirst(c -> lowercase(nodes[c].name) == lowercase(name), nodes[parent].kids)
            if isnothing(k)
                push!(nodes, i == length(p) ? Node(name, 0x02, data) : Node(name, 0x01))
                push!(nodes[parent].kids, length(nodes))
                parent = length(nodes)
            else
                parent = nodes[parent].kids[k]
            end
        end
    end
    # siblings as a balanced binary search tree (length, then upper case)
    function tree(ids)
        isempty(ids) && return 0xffffffff
        m = cld(length(ids), 2)
        n = nodes[ids[m]]
        n.left, n.right = tree(ids[1:m-1]), tree(ids[m+1:end])
        UInt32(ids[m] - 1)
    end
    for n in nodes
        n.child = tree(sort(n.kids; by=c -> (length(nodes[c].name), uppercase(nodes[c].name))))
    end
    small = [n for n in nodes if n.kind == 2 && 0 < n.size < cutoff]
    large = [n for n in nodes if n.kind == 2 && n.size ≥ cutoff]
    # mini stream and mini FAT
    ministream = UInt8[]
    minifat = UInt32[]
    for n in small
        n.start = length(ministream) ÷ M
        k = cld(n.size, M)
        append!(minifat, [UInt32(n.start + i) for i in 1:k-1]); push!(minifat, 0xfffffffe)
        append!(ministream, n.data, zeros(UInt8, k * M - n.size))
    end
    nminifat = cld(4length(minifat), S)
    nmini = cld(length(ministream), S)
    ndir = cld(128length(nodes), S)
    nlarge = sum(n -> cld(n.size, S), large; init=0)
    rest = ndir + nminifat + nmini + nlarge
    nfat, ndifat = 1, 0
    while true
        ndifat = max(0, cld(nfat - 109, S ÷ 4 - 1))
        nfat * (S ÷ 4) ≥ rest + nfat + ndifat && break
        nfat += 1
    end
    total = nfat + ndifat + rest
    fat = fill(0xffffffff, nfat * (S ÷ 4))
    fat[1:nfat] .= 0xfffffffd
    fat[nfat+1:nfat+ndifat] .= 0xfffffffc
    sec = nfat + ndifat
    function alloc(k)
        first = sec
        for i in 0:k-1
            fat[first+i+1] = i == k - 1 ? 0xfffffffe : UInt32(first + i + 1)
        end
        sec += k
        UInt32(first)
    end
    dirstart = alloc(ndir)
    minifatstart = nminifat > 0 ? alloc(nminifat) : 0xfffffffe
    nodes[1].start = nmini > 0 ? alloc(nmini) : 0xfffffffe
    nodes[1].size = length(ministream)
    for n in large
        n.start = alloc(cld(n.size, S))
    end
    @assert sec == total
    b = zeros(UInt8, S * (total + 1))
    b[1:8] = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1]
    poke!(b, 24, 0x003e, 2); poke!(b, 26, version, 2); poke!(b, 28, 0xfffe, 2)
    poke!(b, 30, version == 3 ? 9 : 12, 2); poke!(b, 32, 6, 2)
    poke!(b, 40, version == 3 ? 0 : ndir, 4); poke!(b, 44, nfat, 4); poke!(b, 48, dirstart, 4)
    poke!(b, 56, cutoff, 4); poke!(b, 60, minifatstart, 4); poke!(b, 64, nminifat, 4)
    poke!(b, 68, ndifat > 0 ? nfat : 0xfffffffe, 4); poke!(b, 72, ndifat, 4)
    difat = [UInt32.(0:nfat-1); fill(0xffffffff, 109 + ndifat * (S ÷ 4 - 1) - nfat)]
    for k in 0:108
        poke!(b, 76 + 4k, difat[k+1], 4)
    end
    at(s) = S * (s + 1)
    for d in 0:ndifat-1
        o = at(nfat + d)
        for k in 0:(S÷4-2)
            poke!(b, o + 4k, difat[109+d*(S÷4-1)+k+1], 4)
        end
        poke!(b, o + S - 4, d == ndifat - 1 ? 0xfffffffe : nfat + d + 1, 4)
    end
    for (i, x) in enumerate(fat)
        poke!(b, at((i - 1) ÷ (S ÷ 4)) + 4((i - 1) % (S ÷ 4)), x, 4)
    end
    for (i, n) in enumerate(nodes)
        o = at(dirstart) + 128(i - 1)
        units = transcode(UInt16, n.name)
        for (k, u) in enumerate(units)
            poke!(b, o + 2(k - 1), u, 2)
        end
        poke!(b, o + 64, 2(length(units) + 1), 2)
        b[o+67], b[o+68] = n.kind, 0x01
        poke!(b, o + 68, n.left, 4); poke!(b, o + 72, n.right, 4); poke!(b, o + 76, n.child, 4)
        poke!(b, o + 116, n.size == 0 && n.kind == 2 ? 0xfffffffe : n.start, 4)
        poke!(b, o + 120, n.size, 4)
        poke!(b, o + 124, version == 3 && garbagehigh ? 0xffffffff : 0, 4)
    end
    if nminifat > 0
        for (i, x) in enumerate(minifat)
            poke!(b, at(minifatstart) + 4(i - 1), x, 4)    # consecutive sectors
        end
        for i in length(minifat)+1:nminifat*(S÷4)
            poke!(b, at(minifatstart) + 4(i - 1), 0xffffffff, 4)
        end
    end
    nmini > 0 && (b[at(nodes[1].start)+1:at(nodes[1].start)+length(ministream)] = ministream)
    for n in large
        b[at(n.start)+1:at(n.start)+n.size] = n.data
    end
    write(path, b)
    (; nodes, fat, nfat, ndifat, S, dirstart, minifatstart)
end
