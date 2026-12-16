# Tests of the plot files (Python: the rendering tests of tests/test_plot_core.py).
# Included by julia/HTGApp/test/runtests.jl, or alone:
#
#   julia --project=julia/HTGApp julia/HTGApp/HTGPlotFiles/test/runtests.jl
module PlotFileTests

using HTGEquilibrium, HTGPlotFiles, Test
using HTGEquilibrium: PlotBuild, PlotSpecs
using HTGEquilibrium.PlotSpecs
using HTGPlotFiles: linear_ticks, log_ticks, plan_legend, text_width, wrap_text, Entry

include(joinpath(@__DIR__, "..", "..", "..", "HTGEquilibrium", "test", "plot_tables.jl"))
using .PlotTables: make_tables

number(bytes) = Int(reduce((a, b) -> a << 8 | b, UInt32.(bytes)))
"""(width, height) in px from the PNG header."""
png_size(b) = (@assert(b[2:4] == codeunits("PNG")); (number(b[17:20]), number(b[21:24])))
"""(width, height) in mm from the first <svg> element."""
function svg_size(b)
    m = match(r"<svg[^>]* width=\"([\d.]+)mm\" height=\"([\d.]+)mm\"", String(copy(b)))
    return parse.(Float64, (m[1], m[2]))
end
"""(width, height) in mm from the page's MediaBox."""
function pdf_size(b)
    # as Latin-1: the streams in the file are no valid UTF-8
    m = match(r"/MediaBox\s*\[\s*([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s*\]", String(Char.(b)))
    x0, y0, x1, y1 = parse.(Float64, m.captures)
    return (x1 - x0) / 72 * 25.4, (y1 - y0) / 72 * 25.4
end
near(size, wanted, tolerance) = all(abs.(size .- wanted) .<= tolerance)
has_image(b) = (s = String(Char.(b)); occursin("<image", s) || occursin(r"/Subtype\s*/Image", s))

const X = collect(300.0:50:500)
line(y; kwargs...) = Series(; x=X, y, name="a", kwargs...)
plot(series; title="Amount", kwargs...) =
    PlotSpec(; title, panels=[Panel(; x_label="Temperature [°C]", y_label="Amount [mol]", series, kwargs...)])
heat(z) = PlotSpec(; title="T–P map", panels=[Panel(; x_label="T", y_label="P",
    heatmap=Heatmap(; x=string.(axes(z, 2)), y=string.(axes(z, 1)), z, colourbar="%"))])
"""The PNG is not just a white page."""
drawn(spec; kwargs...) = length(render_bytes(spec; dpi=60, kwargs...)) > 1500

@testset "plot files" begin
    tables = make_tables()
    options = PlotBuild.PlotOptions(; cutoff_C=390.0)
    spec = PlotBuild.build_plot("phases", tables, options)

    @testset "page size: $layout, $format" for layout in keys(PlotSpecs.LAYOUTS), format in PlotSpecs.FORMATS
        width, height = layout == "one" ? (91.5, 70.3) : PlotSpecs.DEFAULT_SIZES_MM[layout]
        b = render_bytes(spec; layout, width_mm=width, height_mm=height, format, dpi=120, theme="Paired", line_width=1.5)
        if format == "PNG"
            @test near(png_size(b), (width, height) ./ 25.4 .* 120, 1)
        else
            @test near((format == "SVG" ? svg_size : pdf_size)(b), (width, height), 0.5)
            @test !has_image(b)
        end
    end

    @testset "single panel: $kind" for kind in ("total", "gas", "cge", "carbon", "map")
        one = PlotBuild.build_plot(kind, kind == "map" ? make_tables(; P=(240.0, 300.0)) : tables)
        b = render_bytes(one; format="pdf", shared_legend=false)
        @test near(pdf_size(b), PlotSpecs.DEFAULT_SIZES_MM["one"], 0.5) && !has_image(b)
        @test !has_image(render_bytes(one; format="SVG"))
    end

    @testset "targets and formats" begin
        mktempdir() do dir
            path = joinpath(dir, "plot.png")
            @test render(spec, path) == path
            @test near(png_size(read(path)), (85, 65) ./ 25.4 .* 300, 1)
            @test_throws ArgumentError render(spec, joinpath(dir, "plot.bmp"))
            @test_throws ArgumentError render(spec, joinpath(dir, "plot"))
            @test readdir(dir) == ["plot.png"]   # nothing half-written
        end
        io = IOBuffer()
        @test render(spec, io; format="svg") === io
        @test startswith(String(take!(io)), "<?xml")
        @test_throws ArgumentError render(spec, io)
        @test_throws ArgumentError render_bytes(spec; layout="circle")
        @test_throws ArgumentError render_bytes(spec; width_mm=0)
        @test render_bytes(spec; layout="grid", dpi=60) == render_bytes(spec; layout="grid", dpi=60)
        @test render_bytes(spec; format="SVG") == render_bytes(spec; format="SVG")
        before = HTGPlotFiles.Makie.current_figure()
        @test fetch(Threads.@spawn drawn(spec))
        @test HTGPlotFiles.Makie.current_figure() === before
    end

    @testset "gaps, equal values and empty plots" begin
        for log in (false, true)
            @test drawn(plot([line(fill(NaN, 5))]; log))
            @test drawn(plot([line(fill(3e-7, 5))]; log))
            @test drawn(plot([line([-1.0, 0.0, 1.0, Inf, 100.0])]; log, vlines=[VLine(; x=300.0, label="first")]))
            @test drawn(plot([Series(; x=[400.0], y=[2.0], name="one point")]; log))
        end
        @test drawn(plot(Series[]))
        # a single point between gaps is drawn, also without markers
        lonely(marker) = plot([line([1.0, 2.0, NaN, 1.5, NaN]; marker, legend=false)])
        without = plot([line([1.0, 2.0, NaN, NaN, NaN]; marker=nothing, legend=false)])
        @test render_bytes(lonely(nothing); dpi=60) != render_bytes(without; dpi=60)
        @test drawn(PlotBuild.build_plot("phases", tables, PlotBuild.PlotOptions(; log=true)); layout="grid", shared_legend=false)
        message = PlotSpec(; title="Gas", panels=[Panel(; empty_message="No points")], message="No points solved yet.")
        @test drawn(message)
        for z in (fill(NaN, 2, 3), fill(5.0, 2, 3), [i == j ? NaN : -1e6 - i for i in 1:12, j in 1:30])
            @test drawn(heat(z))
        end
    end

    @testset "comparison: dashes, bands, line styles" begin
        p = plot([line([1.0, 2, 3, 4, 5]), line([2.0, 2, 3, 4, 4]; dash="dash", marker=nothing, legend=false),
                  Series(; x=[400.0], y=[3.5], name="B", marker="circle-open", lines=false, legend=false)]; bands=[Band(300.0, 400.0, "two results")])
        p.line_styles = [LineStyle("solid", "Result A (lowest Gibbs energy)"), LineStyle("dash", "Result B")]
        labels = [e.label for e in HTGPlotFiles._entries(p, p.panels, "Default")]
        @test labels == ["a", "two results", "Result A (lowest Gibbs energy)", "Result B"]
        @test drawn(p) && drawn(p; shared_legend=false, title=false)
    end

    @testset "legend order" begin
        series = [line(X; name="measured", key="m", colour=NEUTRAL, measured=true), line(X; name="second", key="2", colour=1),
                  line(X; name="first", key="1", colour=0), line(X; name="again", key="1", colour=0), line(X; name="hidden", key="3", legend=false)]
        p = plot(series)
        @test [e.label for e in HTGPlotFiles._entries(p, p.panels, "Default")] == ["first", "second", "measured"]
        # one line that the y label names needs no legend
        cge = PlotBuild.build_plot("cge", tables)
        @test isempty(HTGPlotFiles._entries(cge, cge.panels, "Default"))
    end

    @testset "a legend fits its page and leaves room" begin
        for n in (1, 8, 12), name in ("ammonia", "dihydrogen phosphate"), size in ((233.0, 160.0), (700.0, 160.0), (470.0, 330.0)), lw in (1.5, 3.0)
            plan = plan_legend([Entry(; label="$name $i", colour="#000000", dash="dash") for i in 1:n], size..., lw)
            @test sum(length, plan.columns) == n
            @test plan.width <= size[1] && plan.height <= size[2]
            right = plan.side == :right
            @test (size[1] - right * plan.width) * (size[2] - !right * plan.height) > 0.4 * prod(size)
        end
    end

    @testset "texts" begin
        wrapped = wrap_text("Amount in each phase · mol / kg dry feed · 240 bar", 100)
        @test all(l -> text_width(l) <= 100, split(wrapped, '\n')) && count('\n', wrapped) >= 1
        @test replace(wrapped, '\n' => ' ') == "Amount in each phase · mol / kg dry feed · 240 bar"
        @test wrap_text("aqueous removed ≥ 390 °C", 70) == "aqueous removed\n≥ 390 °C"
        @test replace(wrap_text("averyveryverylongword", 30), '\n' => "") == "averyveryverylongword"
        @test wrap_text("", 50) == ""
        # the bundled font has every character that the plots use
        font = HTGPlotFiles._font()
        @test all(c -> HTGPlotFiles.Makie.FreeTypeAbstraction.glyph_index(font, c) != 0, "°≥·²–×−")
    end

    @testset "ticks" begin
        @test linear_ticks(0, 17, 6) == ([0, 5, 10, 15], ["0", "5", "10", "15"])
        @test linear_ticks(-0.02, 0.66, 5)[2] == ["0", "0.2", "0.4", "0.6"]
        @test linear_ticks(-1.2, 1.1, 3)[2] == ["−1", "0", "1"]
        @test log10.(log_ticks(1e-8, 10, 7)[1]) ≈ [-8, -6, -4, -2, 0]
        @test log_ticks(1.8, 20, 5)[2] == ["2", "5", "10", "20"]
        for (lo, hi) in ((1e-9, 1e9), (1.0, 1.01), (0.3, 4.0), (99.0, 101.0)), ticks in (linear_ticks, log_ticks)
            @test 2 <= length(ticks(lo, hi, 5)[1]) <= 11
        end
    end
end

end # module PlotFileTests
