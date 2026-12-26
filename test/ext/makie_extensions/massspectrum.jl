module TestMassSpectrumMakie

# ─────────────────────────────────────────────────────────────────────────────
# Unit tests for ./ext/makie_extensions/massspectrum.jl
# ─────────────────────────────────────────────────────────────────────────────

using Test
using CairoMakie
using Makie
using JuChrom
using Unitful

# Force-load the Makie extension so the recipe is available
let ext = Base.get_extension(JuChrom, :MakieExtension)
    if ext ≡ nothing
        Base.require_extension(JuChrom, :MakieExtension)
    end
end

CairoMakie.activate!()  # headless backend for tests

@testset "massspectrum argument names" begin
    ext = Base.get_extension(JuChrom, :MakieExtension)
    @test ext ≢ nothing
    @test ext.argument_names(ext.MassSpectrum) == (:mzvalues, :intensities)
end

@testset "massspectrum Makie plot (unitless)" begin
    mz = [100.0, 200.0, 300.0]
    intensities = [10.0, 5.0, 8.0]

    plt = massspectrum(mz, intensities)
    @test plt isa Makie.FigureAxisPlot

    lineseg = plt.plot.linesegments[]
    @test length(lineseg) == 2 * length(mz)  # two points per stick
    labels = plt.plot.mz_labels[]
    @test length(labels) == length(mz)
    @test all(!isempty, string.(labels))
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    @test ax.xlabel[] == "m/z"
    @test ax.ylabel[] == "Intensity [unitless]"
end

@testset "massspectrum Makie plot from MassSpectrum container" begin
    mz = [100.0, 200.0, 300.0]
    intensities = [10.0, 5.0, 8.0]
    ms = MassSpectrum(mz, intensities; attrs=(source=:test,))

    plt = massspectrum(ms)
    @test plt isa Makie.FigureAxisPlot
    @test plt.plot.mzvalues[] == mz
    @test plt.plot.intensities[] == intensities

    lineseg = plt.plot.linesegments[]
    @test length(lineseg) == 2 * length(mz)
end

@testset "massspectrum Makie plot from unitful MassSpectrum container" begin
    mz = [100.0, 200.0, 300.0]
    intensities = [10.0, 5.0, 8.0]
    ms = MassSpectrum(mz, nothing, intensities, u"ms^-1"; attrs=(source=:test,))

    plt = massspectrum(ms)
    @test plt isa Makie.FigureAxisPlot
    @test plt.plot.intensities[] == intensities .* u"ms^-1"

    lineseg = plt.plot.linesegments[]
    @test lineseg[2][2] ≈ 10.0
    @test !(lineseg[2][2] isa Unitful.AbstractQuantity)
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    @test ax.ylabel[] == "Intensity [" * string(u"ms^-1") * "]"
end

@testset "massspectrum Makie plot (unitful m/z)" begin
    mz = [100.0, 150.0]u"Th"
    intensities = [2.0, 3.0]

    plt = massspectrum(mz, intensities)
    @test plt isa Makie.FigureAxisPlot

    labels = plt.plot.mz_labels[]
    stripped = ustrip.(mz)
    @test all(val -> any(lbl -> occursin(string(val), string(lbl)), labels), stripped)
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    @test ax.xlabel[] == "m/z [" * string(u"Th") * "]"
end

@testset "massspectrum Makie plot (unitful intensities)" begin
    mz = [100.0, 150.0]
    intensities = [2.0, 3.0]u"ms^-1"

    plt = massspectrum(mz, intensities)
    @test plt isa Makie.FigureAxisPlot

    lineseg = plt.plot.linesegments[]
    @test lineseg[2][2] ≈ 2.0
    @test lineseg[4][2] ≈ 3.0
    @test !(lineseg[2][2] isa Unitful.AbstractQuantity)
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    limits = ax.finallimits[]
    ymax = limits.origin[2] + limits.widths[2]
    @test ymax > maximum(ustrip.(intensities))
    @test ax.ylabel[] == "Intensity [" * string(u"ms^-1") * "]"

    fig = Figure()
    target_ax = Axis(fig[1, 1])
    massspectrum!(target_ax, mz, intensities)
    @test target_ax.ylabel[] == "Intensity [" * string(u"ms^-1") * "]"
end

@testset "massspectrum Makie plot with unitful mz and intensities" begin
    mz = [100.0, 150.0]u"Th"
    intensities = [2.0, 3.0]u"ms^-1"

    plt = massspectrum(mz, intensities; intensity_threshold=2.5u"ms^-1")
    @test plt isa Makie.FigureAxisPlot
    @test plt.plot.mzvalues[] == ustrip.(Ref(u"Th"), mz)
    @test plt.plot.intensities[] == ustrip.(Ref(u"ms^-1"), intensities)

    labels = plt.plot.mz_labels[]
    @test length(labels) == 1
    @test parse(Float64, string(only(labels))) ≈ 150.0
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    @test ax.xlabel[] == "m/z [" * string(u"Th") * "]"
    @test ax.ylabel[] == "Intensity [" * string(u"ms^-1") * "]"

    fig_both = Figure()
    ax_both = Axis(fig_both[1, 1])
    plot_both = massspectrum!(ax_both, mz, intensities)
    @test plot_both.mzvalues[] == ustrip.(Ref(u"Th"), mz)
    @test plot_both.intensities[] == ustrip.(Ref(u"ms^-1"), intensities)
    @test ax_both.xlabel[] == "m/z [" * string(u"Th") * "]"
    @test ax_both.ylabel[] == "Intensity [" * string(u"ms^-1") * "]"

    fig_mz = Figure()
    ax_mz = Axis(fig_mz[1, 1])
    numeric_intensities = [4.0, 5.0]
    plot_mz = massspectrum!(ax_mz, mz, numeric_intensities)
    @test plot_mz.mzvalues[] == ustrip.(Ref(u"Th"), mz)
    @test plot_mz.intensities[] == numeric_intensities
    @test ax_mz.xlabel[] == "m/z [" * string(u"Th") * "]"
    @test ax_mz.ylabel[] == "Intensity [unitless]"
end

@testset "massspectrum numeric plot kwargs and font helpers" begin
    ext = Base.get_extension(JuChrom, :MakieExtension)
    kwargs = (; linecolor=:red, linewidth=2.0)
    @test ext.massspectrum_numeric_plot_kwargs(kwargs, u"ms^-1") == kwargs

    plot_kwargs = ext.massspectrum_numeric_plot_kwargs(
        (; intensity_threshold=2.0u"s^-1", linecolor=:red),
        u"ms^-1"
    )
    @test plot_kwargs.intensity_threshold ≈ 0.002
    @test plot_kwargs.linecolor == :red
    @test_throws ArgumentError ext.massspectrum_numeric_plot_kwargs(
        (; intensity_threshold=1.0u"s^-1"),
        nothing
    )

    @test ext.massspectrum_measurement_font(:regular) ==
        Makie.to_font(Makie.MAKIE_DEFAULT_THEME.fonts, :regular)
end

@testset "massspectrum intensity threshold suppresses labels" begin
    mz = [100.0, 200.0]
    intensities = [0.5, 10.0]
    plt = massspectrum(mz, intensities; intensity_threshold=1.0)
    labels = plt.plot.mz_labels[]
    @test length(labels) == 1
    val = parse(Float64, string(labels[1]))
    @test val ≈ 200.0
end

@testset "massspectrum unitful intensity threshold suppresses labels" begin
    mz = [100.0, 200.0]
    intensities = [0.5, 10.0]u"ms^-1"
    plt = massspectrum(mz, intensities; intensity_threshold=1.0u"ms^-1")
    labels = plt.plot.mz_labels[]
    @test length(labels) == 1
    val = parse(Float64, string(labels[1]))
    @test val ≈ 200.0
end

@testset "massspectrum y-limits pad above max intensity" begin
    mz = [50.0, 75.0]
    intensities = [1.0, 4.0]
    plt = massspectrum(
        mz,
        intensities;
        mz_label_fontsize=24,
        mz_label_offset=(0, 6),
        mz_label_padding=3
    )
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    limits = ax.finallimits[]
    viewport = ax.scene.viewport[]
    ymin = limits.origin[2]
    ymax = limits.origin[2] + limits.widths[2]
    reservepixels = (1 - maximum(intensities) / ymax) * viewport.widths[2]
    ext = Base.get_extension(JuChrom, :MakieExtension)
    expectedreserve = ext.massspectrum_label_headroom_pixels(
        plt.plot,
        mz,
        intensities,
        nothing
    )
    box = Makie.text_bb(
        string(mz[2]),
        ext.massspectrum_measurement_font(plt.plot.mz_label_font[]),
        plt.plot.mz_label_fontsize[]
    )
    offset_y = plt.plot.mz_label_offset[][2]
    visibletopgap = reservepixels - offset_y - Float64(box.widths[2])

    @test ymax > maximum(intensities)
    @test ymin ≤ 0
    @test reservepixels ≈ expectedreserve atol = 3
    @test visibletopgap ≈ 1.5 * offset_y atol = 3
end

@testset "massspectrum label headroom stays fixed in pixels" begin
    ext = Base.get_extension(JuChrom, :MakieExtension)
    mz = [50.0, 75.0]
    intensities = [1.0, 4.0]

    function reserve_pixels(height)
        fig = Figure(size=(400, height))
        ax = Axis(fig[1, 1])
        plot = massspectrum!(
            ax,
            mz,
            intensities;
            mz_label_fontsize=24,
            mz_label_offset=(0, 6),
            mz_label_padding=3
        )
        viewport = ax.scene.viewport[]
        limits = ax.finallimits[]
        ylimit = limits.origin[2] + limits.widths[2]
        reserve = (1 - maximum(intensities) / ylimit) * viewport.widths[2]
        expected = ext.massspectrum_label_headroom_pixels(plot, mz, intensities, nothing)

        reserve, expected
    end

    reserve_small, expected_small = reserve_pixels(260)
    reserve_tall, expected_tall = reserve_pixels(620)

    @test reserve_small ≈ expected_small atol = 3
    @test reserve_tall ≈ expected_tall atol = 3
    @test reserve_small ≈ reserve_tall atol = 3
end

@testset "massspectrum label headroom updates after resize" begin
    ext = Base.get_extension(JuChrom, :MakieExtension)
    mz = [50.0, 75.0]
    intensities = [1.0, 4.0]
    fig = Figure(size=(400, 260))
    ax = Axis(fig[1, 1])
    plot = massspectrum!(
        ax,
        mz,
        intensities;
        mz_label_fontsize=24,
        mz_label_offset=(0, 6),
        mz_label_padding=3
    )

    function reserve_pixels()
        viewport = ax.scene.viewport[]
        limits = ax.finallimits[]
        ylimit = limits.origin[2] + limits.widths[2]
        (1 - maximum(intensities) / ylimit) * viewport.widths[2]
    end

    expected = ext.massspectrum_label_headroom_pixels(plot, mz, intensities, nothing)
    @test reserve_pixels() ≈ expected atol = 3
    resize!(fig, 400, 620)
    @test reserve_pixels() ≈ expected atol = 3
end

@testset "massspectrum y-limits fallback for nonpositive max intensity" begin
    mz = [10.0, 20.0]
    intensities = [0.0, 0.0]
    plt = massspectrum(mz, intensities)
    ax = only([c for c in plt.figure.content if c isa Makie.Axis])
    limits = ax.finallimits[]
    ymin = limits.origin[2]
    ymax = limits.origin[2] + limits.widths[2]
    @test isapprox(ymin, 0.0; atol=1e-6)
    @test isapprox(ymax, 1.0; atol=1e-6)
end

@testset "massspectrum preserves explicit limits during live updates" begin
    fig = Figure(size=(600, 400))
    ax = Axis(fig[1, 1]; limits=(40, 200, 0, 100), ylabel="Relative intensity (%)")
    plot = massspectrum!(ax, Float64[], Float64[];
        autoylimits=false, show_mz_labels=false)
    @test isempty(plot.linesegments[])
    @test maximum(ax.finallimits[])[2] == 100
    @test ax.ylabel[] == "Relative intensity (%)"

    Makie.update!(plot; arg1=[50.0, 100.0], arg2=[100.0, 20.0])
    @test plot.linesegments[] == Point2f[(50, 0), (50, 100), (100, 0), (100, 20)]
    @test isempty(plot.mz_labels[])
    @test maximum(ax.finallimits[])[2] == 100

    ylims!(ax, 0, 5)
    manual = ax.finallimits[]
    # Replace both arrays atomically as mass grids grow and shrink.
    Makie.update!(plot; arg1=[60.0, 90.0, 150.0], arg2=[2.0, 100.0, 1.0])
    @test length(plot.linesegments[]) == 6
    @test last.(plot.linesegments[][2:2:end]) == [2, 100, 1]
    @test ax.finallimits[] == manual
    resize!(fig, 800, 600)
    @test ax.finallimits[] == manual
    Makie.update!(plot; arg1=[80.0], arg2=[0.0])
    @test plot.linesegments[] == Point2f[(80, 0), (80, 0)]
    @test ax.finallimits[] == manual
    Makie.update!(plot; arg1=Float64[], arg2=Float64[])
    @test isempty(plot.linesegments[])
    @test ax.finallimits[] == manual

    # Labels can be enabled independently, still respecting manually clipped limits.
    Makie.update!(plot; arg1=[60.0, 90.0], arg2=[1.0, 100.0], show_mz_labels=true)
    @test !isempty(plot.mz_labels[])
    @test ax.finallimits[] == manual
    plot.mz_label_fontsize[] = 18
    @test ax.finallimits[] == manual
    plot.show_mz_labels[] = false
    @test isempty(plot.mz_labels[])
    @test isempty(plot.mz_label_positions[])

    plot.autoylimits[] = true
    @test maximum(ax.finallimits[])[2] ≈ 100
    plot.show_mz_labels[] = true
    @test maximum(ax.finallimits[])[2] > 100
    plot.autoylimits[] = false
    ylims!(ax, 0, 5)
    Makie.update!(plot; arg1=[45.0], arg2=[250.0])
    @test maximum(ax.finallimits[])[2] == 5
end

@testset "massspectrum opt-out works with unitful input and regular figures" begin
    plt = massspectrum([50.0, 100.0]u"Th", [2.0, 10.0]u"pA";
        autoylimits=false, show_mz_labels=false, axis=(; limits=(40, 150, 0, 3)))
    @test maximum(plt.axis.finallimits[])[2] == 3
    @test isempty(plt.plot.mz_labels[])
    @test last.(plt.plot.linesegments[][2:2:end]) == [2, 10]
    @test occursin("pA", plt.axis.ylabel[])
end

@testset "massspectrum plots sharing an axis share the Y range" begin
    mz = [43.0, 57.0, 71.0, 85.0]
    for (a, b) in (([60.0, 100.0, 50.0, 20.0], [50.0, 90.0, 40.0, 10.0]),     # same scale
                   ([60.0, 100.0, 50.0, 20.0], [500.0, 5000.0, 400.0, 50.0]),  # 50× larger
                   ([60.0, 100.0, 50.0, 20.0], [-50.0, -90.0, -40.0, -10.0]))  # mirrored
        fig = Figure(size=(500, 300))
        ax = Axis(fig[1, 1])
        p1 = massspectrum!(ax, mz, a)
        p2 = massspectrum!(ax, mz, b)                  # used to overflow the stack
        lo, hi = ax.finallimits[].origin[2], ax.finallimits[].origin[2] + ax.finallimits[].widths[2]
        @test hi > max(maximum(a), maximum(b))         # tallest stick plus label room
        @test lo ≤ min(0, minimum(b))
        @test !isempty(p1.mz_labels[]) && !isempty(p2.mz_labels[])
        # width changes do not move the Y range; height changes do
        resize!(fig, 700, 300)
        @test ax.finallimits[].origin[2] + ax.finallimits[].widths[2] ≈ hi
        resize!(fig, 700, 500)
        @test !(ax.finallimits[].origin[2] + ax.finallimits[].widths[2] ≈ hi)
    end
end

@testset "massspectrum negative intensities are drawn below the axis" begin
    mz = [50.0, 75.0]
    plt = massspectrum(mz, [-1.0, -4.0]; mz_label_offset=(0, 6))
    limits = plt.axis.finallimits[]
    @test limits.origin[2] < -4
    @test limits.origin[2] + limits.widths[2] ≈ 0 atol = 1e-6
    @test last.(plt.plot.linesegments[][2:2:end]) == [-1, -4]
    @test plt.plot.mz_label_aligns[] == fill((:center, :top), length(plt.plot.mz_labels[]))
    @test all(o -> o == Vec2f(0, -6), plt.plot.mz_label_offsets[])

    above = massspectrum(mz, [1.0, 4.0])
    @test all(==((:center, :bottom)), above.plot.mz_label_aligns[])
end

@testset "massspectrum mirror plot" begin
    mz = [43.0, 57.0, 71.0, 296.0]
    query = MassSpectrum(mz, [60.0, 120.0, 55.0, 1.2])
    reference = MassSpectrum(mz, [5500.0, 10000.0, 6000.0, 40.0])
    m = massspectrum(query, reference; figure=(; size=(700, 400)),
        axis=(; title="sample", subtitle="library"))
    @test m isa Makie.FigureAxisPlot
    fig, ax, p = m
    heights = last.(p.linesegments[][2:2:end])
    @test heights[1:4] ≈ [50, 100, 55 / 1.2, 1]                  # base peak scaled to 100
    @test heights[5:8] ≈ [-55, -100, -60, -0.4]                   # drawn below the axis
    @test p.stick_colors[][1:8] == fill(Makie.to_color(:blue), 8)
    @test p.stick_colors[][9:16] == fill(Makie.to_color(:red), 8)
    limits = ax.finallimits[]
    @test limits.origin[2] < -100
    @test limits.origin[2] + limits.widths[2] > 100
    @test ax.ylabel[] == "Relative intensity [%]"
    @test ax.xlabel[] == "m/z"
    @test ax.ytickformat[]([-100.0, -50.0, 0.0, 50.0]) == ["100", "50", "0", "50"]
    @test ax.title[] == "sample" && ax.subtitle[] == "library"
    @test !any(q -> q isa Makie.Text, ax.scene.plots)              # no text outside the plot
    @test only(c for c in p.plots if c isa Makie.HLines).visible[]  # zero line
    below = [position[2] < 0 for position in p.mz_label_positions[]]
    @test any(below) && any(!, below)
    @test p.mz_label_aligns[][below] == fill((:center, :top), count(below))

    # mutating form keeps the caller's axis settings; colors and plot options pass through
    fig = Figure()
    ax = Axis(fig[1, 1]; ylabel="Abundance", ytickformat=v -> string.(v))
    plot = massspectrum!(ax, query, reference; linecolor=:black, mirror_linecolor=:gray,
        show_mz_labels=false)
    @test plot isa Makie.Plot
    @test ax.ylabel[] == "Abundance"
    @test ax.ytickformat[]([-1.0]) == ["-1.0"]
    @test unique(plot.stick_colors[]) == Makie.to_color.([:black, :gray])
    @test isempty(plot.mz_labels[])

    # into the current axis and into a grid position
    current = massspectrum!(query, reference)
    @test current.mzvalues[] == vcat(mz, mz)
    ax2, positioned = massspectrum(fig[2, 1], query, reference; normalize=false)
    @test maximum(last.(positioned.linesegments[])) ≈ 120

    # without normalization, intensities are compared in the query's units
    q = MassSpectrum([50.0, 60.0]u"Th", [2.0, 4.0]u"pA")
    r = MassSpectrum([50.0, 60.0]u"Th", [0.001, 0.003]u"nA")
    raw = massspectrum(q, r; normalize=false, intensity_threshold=1.0u"pA")
    @test last.(raw.plot.linesegments[][2:2:end]) ≈ [2, 4, -1, -3]
    @test raw.axis.ylabel[] == "Intensity [pA]"
    @test raw.axis.xlabel[] == "m/z [Th]"
    unitless = massspectrum(MassSpectrum([50.0], [2.0]), MassSpectrum([50.0], [3.0]);
        normalize=false)
    @test last.(unitless.plot.linesegments[]) ≈ [0, 2, 0, -3]
    @test unitless.axis.ylabel[] == "Intensity [unitless]"
    # normalized spectra may differ in intensity units, not in m/z units
    mixed = massspectrum(q, MassSpectrum([50.0, 60.0]u"Th", [1.0, 2.0]))
    @test last.(mixed.plot.linesegments[][2:2:end]) ≈ [50, 100, -50, -100]

    @test_throws ArgumentError massspectrum(q, MassSpectrum([50.0, 60.0], [1.0, 2.0]u"pA"))
    @test_throws ArgumentError massspectrum(q, MassSpectrum([50.0, 60.0]u"Th", [1.0, 2.0]);
        normalize=false)
end

@testset "massspectrum mirror plot updates live" begin
    mz = [43.0, 57.0, 71.0]
    query = Observable(MassSpectrum(mz, [60.0, 120.0, 30.0]))
    reference = Observable(MassSpectrum(mz, [50.0, 100.0, 40.0]))
    fig = Figure(size=(600, 400))
    ax = Axis(fig[1, 1])
    plot = massspectrum!(ax, query, reference)
    @test last.(plot.linesegments[][2:2:end]) ≈ [50, 100, 25, -50, -100, -40]

    # a new library hit, with other ions, replaces the lower half
    reference[] = MassSpectrum([41.0, 55.0, 69.0, 83.0], [100.0, 80.0, 30.0, 5.0])
    @test plot.mzvalues[] == [mz; 41.0; 55.0; 69.0; 83.0]
    @test last.(plot.linesegments[][2:2:end]) ≈ [50, 100, 25, -100, -80, -30, -5]
    @test "83.0" in plot.mz_labels[] || "69.0" in plot.mz_labels[]
    query[] = MassSpectrum([43.0], [7.0])
    @test last.(plot.linesegments[][2:2:end]) ≈ [100, -100, -80, -30, -5]

    # normalization can be switched on the plot; the Y range and the label follow
    plot.normalize = false
    @test last.(plot.linesegments[][2:2:end]) ≈ [7, -100, -80, -30, -5]
    @test ax.ylabel[] == "Intensity [unitless]"
    plot.normalize = true
    @test ax.ylabel[] == "Relative intensity [%]"
    Makie.update!(plot; arg1=MassSpectrum([50.0], [1.0]u"pA"),
        arg2=MassSpectrum([50.0], [2.0]u"nA"), normalize=false)
    @test last.(plot.linesegments[][2:2:end]) ≈ [1, -2000]
    @test ax.ylabel[] == "Intensity [pA]"
    @test ax.finallimits[].origin[2] < -2000

    # an Observable option, and styles changed on the plot
    normalize = Observable(true)
    other = massspectrum!(Axis(fig[2, 1]), MassSpectrum(mz, [1.0, 2.0, 4.0]),
        MassSpectrum(mz, [4.0, 2.0, 1.0]); normalize=normalize)
    normalize[] = false
    @test last.(other.linesegments[][2:2:end]) ≈ [1, 2, 4, -4, -2, -1]
    other.mirror_linecolor = :green
    @test last(other.stick_colors[]) == Makie.to_color(:green)
end

@testset "massspectrum uses the axis it is added to" begin
    fig = Figure()
    first_ax = Axis(fig[1, 1])
    second_ax = Axis(fig[2, 1])                       # the current axis
    massspectrum!(first_ax, [50.0, 60.0], [10.0, 100.0])
    @test first_ax.xlabel[] == "m/z"
    @test isempty(second_ax.xlabel[])
    @test maximum(first_ax.finallimits[])[2] > 100
    @test current_axis() === second_ax
    ext = Base.get_extension(JuChrom, :MakieExtension)
    @test ext.massspectrum_target_axis() === second_ax  # outside plotting: current axis
end

@testset "massspectrum mirror and limit helpers" begin
    ext = Base.get_extension(JuChrom, :MakieExtension)
    @test ext.massspectrum_relative([2.0, -4.0]) == [50.0, -100.0]
    @test ext.massspectrum_relative([0.0, 0.0]) == [0.0, 0.0]
    @test ext.massspectrum_relative(Float64[]) == Float64[]
    @test ext.massspectrum_relative([1, NaN]) isa Vector{Float64}
    @test ext.massspectrum_percent([1.0, 4.0]u"pA") == [25.0, 100.0]u"percent"
    @test ext.massspectrum_axis_attributes(nothing, u"percent").ylabel ==
        "Relative intensity [%]"
    red, blue = Makie.to_color(:red), Makie.to_color(:blue)
    @test ext.massspectrum_stick_colors([1.0, -1.0], :blue, :red) == [blue, blue, red, red]
    @test ext.massspectrum_stick_colors([1.0], [:green, :green], :red) == [:green, :green]

    # labels set by a plot follow that plot only; user labels stay
    fig = Figure()
    ax = Axis(fig[1, 1])
    owner, other = Ref(1), Ref(2)
    ext.massspectrum_set_axis_label!(ax, :ylabel, "Intensity [pA]", owner)
    ext.massspectrum_set_axis_label!(ax, :ylabel, "Intensity [nA]", other)
    @test ax.ylabel[] == "Intensity [pA]"
    ext.massspectrum_set_axis_label!(ax, :ylabel, "Intensity [nA]", owner)
    @test ax.ylabel[] == "Intensity [nA]"
    ax.ylabel[] = "Signal"
    ext.massspectrum_set_axis_label!(ax, :ylabel, "Intensity [pA]", owner)
    @test ax.ylabel[] == "Signal"

    viewport = Rect2f(0, 0, 400, 200)
    @test ext.massspectrum_ylimits(0.0, 0.0, 10.0, 10.0, viewport) == (0.0, 1.0)
    lo, hi = ext.massspectrum_ylimits(100.0, -50.0, 20.0, 30.0, viewport)
    perpixel = 150 / 150
    @test lo ≈ -50 - 30perpixel && hi ≈ 100 + 20perpixel
    # no room left for the data: 10 % margins instead
    @test all(ext.massspectrum_ylimits(100.0, -50.0, 150.0, 60.0, viewport) .≈ (-55.0, 110.0))
    @test all(ext.massspectrum_ylimits(100.0, 0.0, 10.0, 0.0, nothing) .≈ (0.0, 110.0))
    @test ext.massspectrum_viewport_height(nothing) == 0
    @test ext.massspectrum_viewport_height(Rect2f(0, 0, 10, NaN)) == 0
    @test ext.massspectrum_viewport_height(viewport) == 200
end

end  # module
