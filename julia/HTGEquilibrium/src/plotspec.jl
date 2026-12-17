"""
Plots as plain data, independent of any plotting library (Python: htg/plotspec.py).

A `PlotSpec` holds everything needed to draw a plot (panels, series, labels,
marker lines, shaded ranges). `PlotBuild` makes it from result tables; the app
draws it on screen with Plotly and, for "Save plot", with CairoMakie, from the
same object.

Colours and dashes are resolved only when drawing (`resolve_style`), so another
colour theme or line width does not need a new spec:

- `Series.colour` is a palette index (stable per species, see `assign_colours`)
  or an explicit "#rrggbb".
- `Series.dash === nothing` means automatic: solid, then dashed, dotted and dash-dotted when
  the palette has fewer colours than the index needs.
"""
module PlotSpecs

using ..HTGEquilibrium: OrderedDict, py_format_g

export Series, VLine, Band, Heatmap, LineStyle, Panel, PlotSpec, NEUTRAL, assign_colours, resolve_style

# ---------------------------------------------------------------- look
const PALETTES = OrderedDict(
    "Default" => ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#4d4d4d", "#e377c2"],
    "Set1" => ["#e41a1c", "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#ffff33", "#a65628", "#f781bf", "#999999"],
    "Set2" => ["#66c2a5", "#fc8d62", "#8da0cb", "#e78ac3", "#a6d854", "#ffd92f", "#e5c494", "#b3b3b3"],
    "Set3" => ["#8dd3c7", "#ffffb3", "#bebada", "#fb8072", "#80b1d3", "#fdb462", "#b3de69", "#fccde5", "#d9d9d9",
               "#bc80bd", "#ccebc5", "#ffed6f"],
    "Dark2" => ["#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666"],
    "Accent" => ["#7fc97f", "#beaed4", "#fdc086", "#ffff99", "#386cb0", "#f0027f", "#bf5b17", "#666666"],
    "Paired" => ["#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99", "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6",
                 "#6a3d9a", "#ffff99", "#b15928"],
    "Pastel1" => ["#fbb4ae", "#b3cde3", "#ccebc5", "#decbe4", "#fed9a6", "#ffffcc", "#e5d8bd", "#fddaec", "#f2f2f2"],
    "Pastel2" => ["#b3e2cd", "#fdcdac", "#cbd5e8", "#f4cae4", "#e6f5c9", "#fff2ae", "#f1e2cc", "#cccccc"])
const THEME_LABELS = OrderedDict(name => name in ("Set3", "Pastel1", "Pastel2") ? "$name (light)" : name for name in keys(PALETTES))
const DEFAULT_THEME = "Default"
const LINE_WIDTHS = (1, 1.5, 2, 3, 4)   # px on screen; plot files use 0.75 pt per px
const DEFAULT_LINE_WIDTH = 2
const DASHES = ("solid", "dash", "dot", "dashdot")
# First to fourth round through a palette. Python has no fourth: there the 25th colour
# is solid again, e.g. water the same as nitrogen in a run with 29 species.
const REPEAT_DASHES = ("solid", "dash", "dot", "dashdot")
"""Single neutral lines and the line-style legend."""
const NEUTRAL = "#333333"

palette(theme) = get(PALETTES, theme, PALETTES[DEFAULT_THEME])

"""{name => palette index} (from 0) in the given order. One assignment per run, so a species keeps its colour."""
function assign_colours(names)
    out = OrderedDict{String,Int}()
    for name in names
        haskey(out, name) || (out[name] = length(out))
    end
    return out
end

# ---------------------------------------------------------------- the specification
"""
One line (or set of markers) in a panel.

- `x`, `y`: values; NaN in `y` is a gap (failed point)
- `name`: legend text; `key`: legend group (series with the same key share one entry)
- `colour`: palette index (from 0) or "#rrggbb"
- `dash`: `nothing` (automatic, see `resolve_style`) or one of `DASHES`
- `marker`: `nothing`, "circle", "circle-open" or "square-open"; `lines = false` draws markers only
- `measured`: measured (reference) data rather than a calculation
- `legend = false` keeps the series out of the legend
"""
@kwdef mutable struct Series
    x::Vector{Float64}
    y::Vector{Float64}
    name::String
    colour::Union{Int,String} = 0
    key::String = ""
    dash::Union{Nothing,String} = nothing
    marker::Union{Nothing,String} = "circle"
    lines::Bool = true
    measured::Bool = false
    legend::Bool = true
end

"""Vertical marker line, e.g. the aqueous cut-off (x in the panel's unit)."""
@kwdef struct VLine
    x::Float64
    label::String = ""
    dash::String = "dash"
end

"""Lightly shaded x range, e.g. points with more than one result."""
@kwdef struct Band
    x0::Float64
    x1::Float64
    label::String = ""
end

"""Colour map over a grid; `z[i, j]` belongs to `y[i]`, `x[j]` (tick texts); NaN = no value."""
@kwdef struct Heatmap
    x::Vector{String}
    y::Vector{String}
    z::Matrix{Float64}
    colourbar::String = ""
end

"""Entry of the line-style legend, e.g. LineStyle("dash", "Result B")."""
struct LineStyle
    dash::String
    label::String
end

"""One set of axes. With `empty_message` the panel shows that text instead of a plot."""
@kwdef mutable struct Panel
    title::String = ""
    x_label::String = ""
    y_label::String = ""
    series::Vector{Series} = Series[]
    log::Bool = false
    empty_message::Union{Nothing,String} = nothing
    vlines::Vector{VLine} = VLine[]
    bands::Vector{Band} = Band[]
    heatmap::Union{Nothing,Heatmap} = nothing
    key::String = ""
end
Base.isempty(p::Panel) = p.empty_message !== nothing

"""
A whole plot: title, panels on a `rows` x `cols` grid (row by row), optional
line-style legend. `kind` is a key of `PlotBuild.PLOTS`; `message` is shown when
there is nothing to draw (e.g. no points yet).
"""
@kwdef mutable struct PlotSpec
    title::String
    panels::Vector{Panel}
    kind::String = ""
    rows::Int = 1
    cols::Int = 1
    line_styles::Vector{LineStyle} = LineStyle[]
    message::String = ""
end

"""
(colour "#rrggbb", dash) of a series in a theme. Indices beyond the palette wrap
around; the second round is dashed, the third dotted, the fourth dash-dotted (an explicit dash is kept).
"""
function resolve_style(series::Series, theme=DEFAULT_THEME)
    series.colour isa String && return series.colour, something(series.dash, "solid")
    colours = palette(theme)
    round, i = divrem(series.colour, length(colours))
    return colours[i+1], something(series.dash, REPEAT_DASHES[mod1(round + 1, length(REPEAT_DASHES))])
end

"""
(smallest, largest) x of a panel's series and marker lines, or `nothing`: the
whole grid is shown, also where the values are gaps.
"""
function x_extent(panel::Panel)
    xs = Float64[v for s in panel.series for v in s.x if isfinite(v)]
    append!(xs, (v.x for v in panel.vlines))
    for b in panel.bands
        push!(xs, b.x0, b.x1)
    end
    isempty(xs) && return nothing
    lo, hi = extrema(xs)
    return hi > lo ? (lo, hi) : nothing
end

# ---------------------------------------------------------------- layouts of plot files
const LAYOUTS = OrderedDict("one" => "One panel", "grid" => "All four, 2 × 2", "row" => "All four, in a row",
                            "present" => "Phases present, in a row")
const LAYOUT_CAPTIONS = Dict("one" => "", "grid" => "As shown on the Results tab", "row" => "One row of four panels")
const DEFAULT_SIZES_MM = Dict("one" => (85, 65), "grid" => (170, 130), "row" => (250, 65), "present" => (190, 65))
const FORMATS = ("PNG", "SVG", "PDF")
const DEFAULT_DPI = 300

"""Layouts offered for a spec, in display order: {key => caption}. "Phases present" only when a panel is empty."""
function layout_options(spec::PlotSpec)
    out = OrderedDict{String,String}("one" => LAYOUT_CAPTIONS["one"])
    length(spec.panels) < 4 && return out
    out["grid"], out["row"] = LAYOUT_CAPTIONS["grid"], LAYOUT_CAPTIONS["row"]
    0 < count(!isempty, spec.panels) < length(spec.panels) && (out["present"] = present_caption(spec))
    return out
end

""""Gas, Aqueous, Solid (no organic liquid at any point)"."""
function present_caption(spec::PlotSpec)
    present = join((p.title for p in spec.panels if !isempty(p)), ", ")
    missing_ = [lowercase(p.title) for p in spec.panels if isempty(p)]
    return isempty(missing_) ? present : "$present (no $(join(missing_, ", ", " or ")) at any point)"
end

"""(panel indices, rows, cols) of a layout; `panel` (1-based) is the one shown by "one"."""
function layout_panels(spec::PlotSpec, layout="one", panel=1)
    n = length(spec.panels)
    (layout == "one" || n == 1) && return [clamp(Int(panel), 1, n)], 1, 1
    layout == "grid" && return collect(1:n), cld(n, 2), 2
    layout == "row" && return collect(1:n), 1, n
    if layout == "present"
        present = findall(!isempty, spec.panels)
        isempty(present) && (present = [1])
        return present, 1, length(present)
    end
    throw(ArgumentError("unknown layout \"$layout\""))
end

""""3 panels · 190 × 65 mm · PDF"."""
function summary_line(spec::PlotSpec, layout, width_mm, height_mm, format, panel=1)
    n = length(layout_panels(spec, layout, panel)[1])
    return "$n panel$(n == 1 ? "" : "s") · $(py_format_g(width_mm, 6)) × $(py_format_g(height_mm, 6)) mm · $(uppercase(format))"
end

end # module PlotSpecs
