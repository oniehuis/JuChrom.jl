module TestCompoundFiles

# ─────────────────────────────────────────────────────────────────────────────
# Unit tests for CompoundFiles.jl (compound-file reader used by the Shimadzu loader)
# ─────────────────────────────────────────────────────────────────────────────

using Random
using Test

using JuChrom
using JuChrom.InputOutput
using JuChrom.CompoundFiles
import JuChrom.CompoundFiles: chain, readsectors

include(joinpath(@__DIR__, "cfbwriter.jl"))

# ── Fixtures ─────────────────────────────────────────────────────────────────

const RNG = Xoshiro(20261224)

const V3STREAMS = [
    ["a"] => rand(RNG, UInt8, 100),
    ["Storage", "small"] => rand(RNG, UInt8, 4095),     # largest mini-stream size
    ["Storage", "big"] => rand(RNG, UInt8, 4096),       # smallest regular size
    ["Storage", "Inner", "x"] => rand(RNG, UInt8, 70_000),
    ["empty"] => UInt8[],
    ["t"] => rand(RNG, UInt8, 10),                      # one mini sector
    ["\x05SummaryInformation"] => rand(RNG, UInt8, 300)]

const QGDSTREAMS = [
    ["GCMS Raw Data", "MS Raw Data"] => rand(RNG, UInt8, 300_000),
    ["GCMS Raw Data", "Retention Time"] => rand(RNG, UInt8, 3684),
    ["GCMS Raw Data", "TIC Data"] => rand(RNG, UInt8, 7368)]

# ── Helpers ──────────────────────────────────────────────────────────────────

function check(path, st)
    cf = CompoundFile(path)
    @test isolefile(path)
    @test sort(streams(cf)) == sort(first.(st))
    @test all(hasstream(cf, s) for (s, _) in st)
    @test all(readstream(cf, s) == d for (s, d) in st)
    cf
end

# Copy of `bytes` with little-endian values written at zero-based offsets
function patched(bytes, edits...)
    b = copy(bytes)
    for (offset, value, n) in edits
        poke!(b, offset, value, n)
    end
    b
end

entryoffset(info, name) =
    info.S * (info.dirstart + 1) + 128 * (findfirst(n -> n.name == name, info.nodes) - 1)
fatoffset(info, s) = info.S * (s ÷ (info.S ÷ 4) + 1) + 4 * (s % (info.S ÷ 4))
node(info, name) = info.nodes[findfirst(n -> n.name == name, info.nodes)]

function written(dir, name, bytes)
    path = joinpath(dir, name)
    write(path, bytes)
    path
end

# ─────────────────────────────────────────────────────────────────────────────
# Tests
# ─────────────────────────────────────────────────────────────────────────────

@testset "valid files" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        writecfb(p, V3STREAMS)
        cf = check(p, V3STREAMS)
        @test cf.version == 3
        @test cf.sectorsize == 512
        @test cf.minisize == 64
        @test cf.cutoff == 4096
        @test sprint(show, cf) == "CompoundFile($(repr(p)), version 3, 7 streams)"
        @test hasstream(cf, ["storage", "INNER", "X"])              # case-insensitive
        @test readstream(cf, "Storage/Inner/x") == V3STREAMS[4][2]  # path as one string
        @test readstream(cf, ("Storage", "big")) == V3STREAMS[3][2] # any collection
        @test readstream(cf, ["empty"]) == UInt8[]

        # version 3 sizes: the upper 32 bits are ignored
        g = joinpath(dir, "garbage.cfb")
        writecfb(g, V3STREAMS; garbagehigh=true)
        check(g, V3STREAMS)

        # more FAT sectors than the 109 DIFAT entries of the header hold
        h = joinpath(dir, "difat.cfb")
        big = [["huge"] => rand(RNG, UInt8, 7_600_000), ["tiny"] => rand(RNG, UInt8, 10)]
        @test writecfb(h, big).ndifat == 1
        check(h, big)

        # version 4 (4096-byte sectors), as used by Shimadzu .qgd files
        q = joinpath(dir, "run.qgd")
        writecfb(q, QGDSTREAMS; version=4)
        cq = check(q, QGDSTREAMS)
        @test cq.version == 4
        @test cq.sectorsize == 4096

        # only mini-stream streams, no regular stream
        m = joinpath(dir, "mini.cfb")
        writecfb(m, [["only"] => rand(RNG, UInt8, 1000)])
        @test length(readstream(CompoundFile(m), ["only"])) == 1000

        # no stream at all
        e = joinpath(dir, "none.cfb")
        writecfb(e, Pair{Vector{String}, Vector{UInt8}}[])
        @test streams(CompoundFile(e)) == Vector{String}[]
    end
end

@testset "fragmented sector chain" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        info = writecfb(p, V3STREAMS)
        x = node(info, "x")
        s0 = Int(x.start)
        b = read(p)
        # swap the first two sectors of x and relink: start → s0+1 → s0 → s0+2
        at(s) = info.S * (s + 1)
        first2 = b[at(s0)+1:at(s0 + 2)]
        b[at(s0)+1:at(s0 + 2)] = [first2[info.S+1:end]; first2[1:info.S]]
        f = patched(b, (fatoffset(info, s0 + 1), s0, 4), (fatoffset(info, s0), s0 + 2, 4),
            (entryoffset(info, "x") + 116, s0 + 1, 4))
        cf = CompoundFile(written(dir, "fragmented.cfb", f))
        @test readstream(cf, ["Storage", "Inner", "x"]) == V3STREAMS[4][2]
    end
end

@testset "lookup misses" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        writecfb(p, V3STREAMS)
        cf = CompoundFile(p)
        @test !hasstream(cf, ["Storage"])                 # a storage, not a stream
        @test !hasstream(cf, ["Storage", "none"])
        @test !hasstream(cf, ["none", "x"])
        @test_throws FileFormatError readstream(cf, ["Storage"])
        @test_throws FileFormatError readstream(cf, ["none"])
        err = try; readstream(cf, "Storage/none"); nothing; catch e; e; end
        @test occursin("has no stream Storage/none", sprint(showerror, err))
    end
end

@testset "not a compound file" begin
    mktempdir() do dir
        n = written(dir, "plain.txt", Vector{UInt8}("just text, longer than eight bytes"))
        @test !isolefile(n)
        @test !isolefile(written(dir, "short", UInt8[0xd0, 0xcf]))
        @test !isolefile(joinpath(dir, "absent"))
        @test !isolefile(dir)
        @test_throws FileFormatError CompoundFile(n)
        stub = written(dir, "stub.cfb",
            [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1, zeros(UInt8, 100)...])
        @test isolefile(stub)
        @test_throws FileFormatError CompoundFile(stub)      # header cut short
    end
end

@testset "invalid header" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        writecfb(p, V3STREAMS)
        b = read(p)
        bad(name, edits...) = written(dir, name, patched(b, edits...))
        @test_throws FileFormatError CompoundFile(bad("bom.cfb", (28, 0xfeff, 2)))
        @test_throws FileFormatError CompoundFile(bad("version.cfb", (26, 5, 2)))
        @test_throws FileFormatError CompoundFile(bad("shift.cfb", (30, 12, 2)))
        @test_throws FileFormatError CompoundFile(bad("minishift.cfb", (32, 7, 2)))
    end
end

@testset "corrupt allocation tables" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        info = writecfb(p, V3STREAMS)
        b = read(p)
        bad(name, edits...) = written(dir, name, patched(b, edits...))
        # DIFAT chain pointing beyond the file
        @test_throws FileCorruptionError CompoundFile(
            bad("difatchain.cfb", (68, 0x00ffffff, 4), (72, 1, 4)))
        # more FAT sectors claimed than the DIFAT lists
        @test_throws FileCorruptionError CompoundFile(bad("nfat.cfb", (44, 200, 4)))
        # FAT sector beyond the end of the file
        @test_throws FileCorruptionError CompoundFile(bad("fatsector.cfb", (76, 0x00ffffff, 4)))
        # mini FAT chain shorter than its declared sector count
        @test_throws FileCorruptionError CompoundFile(bad("minifat.cfb", (64, 50, 4)))

        # a DIFAT sector listed twice in its own chain
        h = joinpath(dir, "difat.cfb")
        big = [["huge"] => rand(RNG, UInt8, 7_600_000)]
        dinfo = writecfb(h, big)
        d = read(h)
        selfref = dinfo.S * (dinfo.nfat + 1) + dinfo.S - 4        # next-pointer of DIFAT 0
        @test_throws FileCorruptionError CompoundFile(
            written(dir, "difatcycle.cfb", patched(d, (selfref, dinfo.nfat, 4), (72, 2, 4))))
    end
end

@testset "corrupt directory" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        info = writecfb(p, V3STREAMS)
        b = read(p)
        bad(name, edits...) = written(dir, name, patched(b, edits...))
        root = entryoffset(info, "Root Entry")
        @test_throws FileCorruptionError CompoundFile(bad("noroot.cfb", (root + 66, 1, 1)))
        @test_throws FileCorruptionError CompoundFile(bad("nodir.cfb", (48, 0xfffffffe, 4)))
        # child pointing outside the directory
        cf = CompoundFile(bad("child.cfb", (root + 76, 0x0000ffff, 4)))
        @test_throws FileCorruptionError streams(cf)
        @test_throws FileCorruptionError hasstream(cf, ["a"])
        # sibling tree with a cycle
        child = Int(info.nodes[1].child)
        cyc = CompoundFile(bad("cycle.cfb",
            (info.S * (info.dirstart + 1) + 128 * child + 68, child, 4)))
        @test_throws FileCorruptionError streams(cyc)
    end
end

@testset "corrupt or truncated streams" begin
    mktempdir() do dir
        p = joinpath(dir, "v3.cfb")
        info = writecfb(p, V3STREAMS)
        b = read(p)
        bad(name, edits...) = written(dir, name, patched(b, edits...))
        x = node(info, "x")
        xpath = ["Storage", "Inner", "x"]
        stop = info.S * (x.start + 1) + x.size                   # end of x's data
        @test stop < length(b)

        # the last sector may be cut short after the end of the stream ...
        short = CompoundFile(written(dir, "short.cfb", b[1:stop]))
        @test readstream(short, xpath) == V3STREAMS[4][2]
        # ... but not before it: within the last sector or whole sectors missing
        partial = CompoundFile(written(dir, "partial.cfb", b[1:stop-10]))
        err = try; readstream(partial, xpath); nothing; catch e; e; end
        @test err isa FileCorruptionError
        @test occursin("data beyond the end of the file", sprint(showerror, err))
        cut = CompoundFile(written(dir, "cut.cfb", b[1:stop-1000]))
        err = try; readstream(cut, xpath); nothing; catch e; e; end
        @test err isa FileCorruptionError
        @test occursin("lies beyond the end of the file", sprint(showerror, err))

        # invalid sector, cyclic chain, chain shorter than the stream
        xentry = entryoffset(info, "x")
        @test_throws FileCorruptionError readstream(
            CompoundFile(bad("invalid.cfb", (xentry + 116, 0xfffffffd, 4))), xpath)
        s = Int(x.start)
        @test_throws FileCorruptionError readstream(
            CompoundFile(bad("cyclic.cfb", (fatoffset(info, s), s, 4))), xpath)
        @test_throws FileCorruptionError readstream(
            CompoundFile(bad("long.cfb", (xentry + 120, 2x.size, 4))), xpath)

        # mini sector outside the mini stream
        nmini = length(CompoundFile(p).minifat)
        @test_throws FileCorruptionError readstream(
            CompoundFile(bad("mini.cfb", (entryoffset(info, "t") + 116, nmini - 1, 4))), ["t"])

        # file cut inside the mini stream
        m = joinpath(dir, "mini.cfb")
        minfo = writecfb(m, [["only"] => rand(RNG, UInt8, 1000)])
        mb = read(m)
        ministart = minfo.S * (minfo.nodes[1].start + 1)
        mcut = CompoundFile(written(dir, "minicut.cfb", mb[1:ministart+700]))
        @test_throws FileCorruptionError readstream(mcut, ["only"])
    end
end

@testset "internal helpers" begin
    @test chain(UInt32[1, 0xfffffffe], 0, 2) == UInt32[0, 1]
    @test chain(UInt32[1, 0xfffffffe], 0xfffffffe, 2) == UInt32[]
    @test chain(UInt32[1, 2, 0xfffffffe], 0, 3; need=2) == UInt32[0, 1]
    @test_throws FileCorruptionError chain(UInt32[1, 0xfffffffe], 0, 1)
    @test_throws FileCorruptionError chain(UInt32[0], 0, 1)
    @test_throws FileCorruptionError chain(UInt32[0xfffffffe], 0, 1; need=2)
    @test_throws FileCorruptionError chain(UInt32[5], 0, 1)
    mktemp() do path, io
        write(io, collect(UInt8, 0:255), collect(UInt8, 0:255))     # 2 sectors of 256
        flush(io)
        seekstart(io)
        # sector s starts at byte (s + 1) * 128
        @test readsectors(io, 128, [0, 2]) == [collect(UInt8, 128:255); collect(UInt8, 128:255)]
        @test readsectors(io, 128, [1]) == collect(UInt8, 0:127)
        @test readsectors(io, 128, [3]; need=0) == zeros(UInt8, 128)
        @test_throws FileCorruptionError readsectors(io, 128, [3])
    end
end

end  # module TestCompoundFiles
