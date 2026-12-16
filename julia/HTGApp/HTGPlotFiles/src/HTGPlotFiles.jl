"""
Plot files: draws a `PlotSpec` with CairoMakie as PNG, SVG or PDF at an exact
page size in mm (Python: render_matplotlib in htg/plotrender.py).

Line widths are 0.75 pt per px on screen, texts 8 pt and titles 9 pt, also in
the PNG. The page is laid out in points: first the title and the legend (their
size is measured), then the axes in the space that is left.
"""
module HTGPlotFiles

using CairoMakie
using CairoMakie: Makie
using CairoMakie.PrecompileTools: @compile_workload
# named one by one: Makie has a PlotSpec and a Band of its own
using HTGEquilibrium.PlotSpecs: Band, Heatmap, LineStyle, Panel, PlotSpec, Series, VLine, NEUTRAL, DEFAULT_DPI,
                                DEFAULT_LINE_WIDTH, DEFAULT_SIZES_MM, DEFAULT_THEME, FORMATS, layout_panels, resolve_style, x_extent

export render, render_bytes

const PT_PER_PX = 0.75
const TEXT_PT, TITLE_PT, LINE_HEIGHT = 8.0, 9.0, 1.25
"""Smaller legend texts are used only when the axes would become too small."""
const LEGEND_PTS = (TEXT_PT, 7.0, 6.0, 5.0, 4.0)
const MIN_AXES_PT = (95.0, 65.0)
const MARGIN, GAP = 4.0, 6.0       # page edge; between title, axes and legend [pt]
const OVERHANG = 4.0               # right of the axes: half of the last tick label may stick out [pt]
const LEGEND_LINE = 2.0            # thickest line in a legend [pt]; thicker ones would need much longer samples
"""Space for tick and axis labels beside and below the axes [pt]: an estimate, to choose legends and ticks."""
const LABELS_PT = (42.0, 28.0)
"""Figure units per point. Makie rounds sizes to whole units, so a unit is made small."""
const PT = 10
const FONT = "TeX Gyre Heros Makie"   # comes with Makie: the same text on every computer
const GREY, BAND_COLOUR = "#757575", ("#9e9e9e", 0.2)
"""On, off, ... lengths in line widths, cumulative (Matplotlib's patterns)."""
const DASH = Dict("solid" => nothing, "dash" => Linestyle([0, 3.7, 5.3]), "dot" => Linestyle([0, 1, 2.65]),
                  "dashdot" => Linestyle([0, 6.4, 8, 9, 10.6]))
"""Makie keeps some global state (fonts, current figure): one plot at a time."""
const RENDER_LOCK = ReentrantLock()

# ---------------------------------------------------------------- the two entry points
"""
    render(spec, target; layout="one", width_mm, height_mm, format, dpi=300, shared_legend=true,
           theme="Default", line_width=2, panel=1, title=true) -> target

Write `spec` to a path or an `IO`. `layout`, `panel`: see `PlotSpecs.layout_panels`;
the page size defaults to `DEFAULT_SIZES_MM[layout]`; `format` ("PNG", "SVG", "PDF")
to the path's suffix; `dpi` is for PNG. `shared_legend`: one legend for the
page instead of one per panel. `title`: draw the plot title.
"""
function render(spec::PlotSpec, target::Union{AbstractString,IO}; format=nothing, kwargs...)
    if format === nothing
        target isa IO && throw(ArgumentError("give the format (PNG, SVG or PDF) when writing to a stream"))
        format = lstrip(splitext(target)[2], '.')
    end
    bytes = render_bytes(spec; format, kwargs...)   # first, so that an error leaves no half-written file
    write(target, bytes)
    return target
end

"""    render_bytes(spec; format="PNG", kwargs...) -> Vector{UInt8}

The file's content; keywords as `render`."""
function render_bytes(spec::PlotSpec; format="PNG", layout="one", width_mm=nothing, height_mm=nothing, dpi=DEFAULT_DPI, kwargs...)
    format = uppercase(string(format))
    format in FORMATS || throw(ArgumentError("unknown plot format \"$format\": use PNG, SVG or PDF"))
    default = get(DEFAULT_SIZES_MM, layout, DEFAULT_SIZES_MM["one"])
    mm = Float64.((something(width_mm, default[1]), something(height_mm, default[2])))
    all(v -> isfinite(v) && v > 0, (mm..., dpi)) || throw(ArgumentError("page size and dpi must be positive"))
    return lock(RENDER_LOCK) do
        before = Makie.current_figure()
        try
            _encode(_figure(spec, layout, mm ./ 25.4 .* 72; kwargs...), format, mm, dpi)
        finally
            # Makie would keep every figure in memory (about 20 MB each)
            fig = Makie.current_figure()
            fig === before || fig === nothing || Makie.free(fig.scene)
            Makie.current_figure!(before)
        end
    end
end

function _encode(fig, format, mm, dpi)
    # PDF 1.4: journals accept it, and its page size is readable as plain text
    config = CairoMakie.ScreenConfig(dpi / (72PT), 1 / PT, :best, false, false, "1.4")
    io = IOBuffer()
    if format == "PNG"
        img = _on_white.(Makie.colorbuffer(CairoMakie.Screen(fig.scene, config)))
        Makie.FileIO.save(Makie.FileIO.Stream{Makie.FileIO.format"PNG"}(io), img; dpi)   # dpi: Word etc. show the size in mm
        return take!(io)
    end
    mime = format == "SVG" ? MIME("image/svg+xml") : MIME("application/pdf")
    Makie.backend_show(CairoMakie.Screen(fig.scene, config, io, mime), io, mime, fig.scene)
    format == "PDF" && return take!(io)
    # Cairo writes whole px without a unit, which some programs read as points
    size = SubstitutionString("<svg\\1 width=\"$(mm[1])mm\" height=\"$(mm[2])mm\"")
    return Vector{UInt8}(replace(String(take!(io)), r"<svg([^>]*?) width=\"[^\"]*\" height=\"[^\"]*\"" => size; count=1))
end

"""Opaque colour of a (premultiplied) pixel: the page may end within the last row of pixels."""
_on_white(c) = Makie.RGB{Makie.N0f8}((min(1, Float32(f(c)) + 1 - Float32(Makie.alpha(c))) for f in (Makie.red, Makie.green, Makie.blue))...)

# ---------------------------------------------------------------- texts
_font() = Makie.to_font(FONT)
text_width(s, pt=TEXT_PT) = pt * sum(c -> Makie.FreeTypeAbstraction.hadvance(Makie.FreeTypeAbstraction.get_extent(_font(), c)), s; init=0.0)
n_lines(s) = count('\n', s) + 1

"""`s` broken at spaces into lines of at most `width` points (a longer word is cut, "≥ 390 °C" stays together)."""
function wrap_text(s, width, pt=TEXT_PT)
    lines = [""]
    for word in split(replace(s, r"(?<=[≥\d]) (?=[\d°KbM])" => '\u00a0'), ' '; keepempty=false)
        longer = isempty(lines[end]) ? String(word) : "$(lines[end]) $word"
        if text_width(longer, pt) <= width
            lines[end] = longer
            continue
        end
        isempty(lines[end]) || push!(lines, "")
        for c in word
            isempty(lines[end]) || text_width(lines[end] * c, pt) <= width || push!(lines, "")
            lines[end] *= c
        end
    end
    return replace(join(lines, '\n'), '\u00a0' => ' ')
end

_text!(scene, x, y, text; pt=TEXT_PT, kwargs...) =
    text!(scene, Point2f(x, y); text, fontsize=pt * PT, font=_font(), space=:pixel, kwargs...)

# ---------------------------------------------------------------- legends
"""One legend entry: a line, a marker or both (`nothing` = without), or a shaded patch."""
@kwdef struct Entry
    label::String
    colour::String
    dash::Union{Nothing,String} = nothing
    marker::Union{Nothing,String} = nothing
    patch::Bool = false
end

"""Entries of `panels`: one per key in palette order, measured data, shaded ranges, then the line styles."""
function _entries(spec, panels, theme)
    found = Dict{String,Tuple{Any,Entry}}()
    for p in panels, s in p.series
        key = isempty(s.key) ? s.name : s.key
        (s.legend && !isempty(s.name) && !haskey(found, key)) || continue
        colour, dash = resolve_style(s, theme)
        order = (s.measured, s.colour isa Int ? s.colour : 10^6, length(found))
        found[key] = (order, Entry(; label=s.name, colour, dash=s.lines ? dash : nothing, s.marker))
    end
    out = last.(sort!(collect(values(found)); by=first))
    # a single line that the y label already names needs no legend
    length(out) == 1 && isempty(spec.line_styles) && all(p -> startswith(p.y_label, out[1].label), panels) && empty!(out)
    for label in unique(b.label for p in panels for b in p.bands if !isempty(b.label))
        push!(out, Entry(; label, colour="", patch=true))
    end
    return append!(out, (Entry(; s.label, colour=NEUTRAL, s.dash) for s in spec.line_styles))
end

"""A laid-out legend: `columns` of entries, wrapped texts, size and line length `handle` in points; `side`: :right, :below, :inside or :none."""
struct LegendPlan
    side::Symbol
    pt::Float64
    handle::Float64
    columns::Vector{Vector{Entry}}
    width::Float64
    height::Float64
end
const NO_LEGEND = LegendPlan(:none, TEXT_PT, 0, [], 0, 0)

_row_height(e, pt) = pt * LINE_HEIGHT * n_lines(e.label) + 1
_column_width(column, pt, handle) = handle + 4 + maximum(text_width(l, pt) for e in column for l in split(e.label, '\n'))

function _arrange(entries, side, n_columns, pt, max_width, lw)
    # long enough to show a whole dash pattern
    handle = any(e -> !(e.dash in (nothing, "solid")), entries) ? max(18.0, 11min(lw, LEGEND_LINE)) : 18.0
    # words stay whole: the result may be wider than asked for, then it is not used
    max_width = max(max_width, handle + 4.1 + maximum(text_width(word, pt) for e in entries for word in split(e.label); init=0.0))
    wrapped = [Entry(wrap_text(e.label, max_width - handle - 4, pt), e.colour, e.dash, e.marker, e.patch) for e in entries]
    columns = collect.(Iterators.partition(wrapped, cld(length(wrapped), n_columns)))
    width = sum(_column_width(c, pt, handle) for c in columns) + 10 * (length(columns) - 1)
    return LegendPlan(side, pt, handle, columns, width, maximum(sum(_row_height(e, pt) for e in c) for c in columns))
end

"""
Where the legend leaves most room for the axes: right of them or below, in one
or more columns. The text shrinks only if the axes get too small.
"""
function plan_legend(entries, width, height, lw, rows=1, cols=1)
    isempty(entries) && return NO_LEGEND
    best, best_area = NO_LEGEND, -Inf
    for pt in LEGEND_PTS, side in (:right, :below), n in 1:min(length(entries), 6),
        limit in (side == :right ? (0.45width,) : (width, (width - 10(n - 1)) / n))   # below: names whole, or broken to fit n columns

        plan = _arrange(entries, side, n, pt, limit, lw)
        (plan.width > width || plan.height > height) && continue
        w = (width - (side == :right) * (plan.width + GAP)) / cols - LABELS_PT[1]
        h = (height - (side == :below) * (plan.height + GAP)) / rows - LABELS_PT[2]
        w, h = min(w, 2.2h), min(h, 2.2w)   # more of a very flat or narrow shape is no gain
        area = min(w, h) <= 0 ? min(w, h) : w * h * (side == :right ? 1.15 : 1.0)   # right unless below is clearly better
        any(e -> '\n' in e.label, Iterators.flatten(plan.columns)) && (area -= 0.1abs(area))   # rather no broken names
        # a smaller text must gain room that is needed
        if area > best_area && (pt == TEXT_PT || best_area < prod(MIN_AXES_PT))
            best, best_area = plan, area
        end
    end
    best.side == :none && @warn "the page is too small for the legend" entries = length(entries)
    return best
end

"""Draw a legend with its top left corner at (x, y) [points from the lower left page corner]."""
function _draw_legend!(scene, plan, x, y, lw)
    lw = min(lw, LEGEND_LINE)
    for column in plan.columns
        top = y
        for e in column
            middle, h = top - plan.pt * LINE_HEIGHT / 2, _row_height(e, plan.pt)
            ends = [Point2f(x, middle) * PT, Point2f(x + plan.handle, middle) * PT]
            e.patch && poly!(scene, Rect2f(x * PT, (middle - plan.pt / 2) * PT, plan.handle * PT, plan.pt * PT); color=BAND_COLOUR)
            e.dash === nothing || lines!(scene, ends; color=e.colour, linewidth=lw * PT, linestyle=DASH[e.dash])
            e.marker === nothing || _markers!(scene, [sum(ends) / 2], e.marker, e.colour, lw)
            _text!(scene, (x + plan.handle + 4) * PT, (top - h / 2) * PT, e.label; pt=plan.pt, align=(:left, :center))
            top -= h
        end
        x += _column_width(column, plan.pt, plan.handle) + 10
    end
end

# ---------------------------------------------------------------- the page
"""The figure of a spec on a page of `page` = (width, height) points."""
function _figure(spec, layout, page; shared_legend=true, theme=DEFAULT_THEME, line_width=DEFAULT_LINE_WIDTH, panel=1, title=true)
    indices, rows, cols = layout_panels(spec, layout, panel)
    panels, lw = spec.panels[indices], line_width * PT_PER_PX
    width, height = page .- 2MARGIN
    heading = length(panels) == 1 && !isempty(panels[1].title) ? "$(spec.title) · $(panels[1].title)" : spec.title
    heading = title ? replace(wrap_text(heading, width, TITLE_PT), " ·\n" => "\n", "\n· " => "\n") : ""
    title_height = isempty(heading) ? 0.0 : TITLE_PT * LINE_HEIGHT * n_lines(heading) + GAP / 2
    height -= title_height
    shared = shared_legend && isempty(spec.message) ? plan_legend(_entries(spec, panels, theme), width, height, lw, rows, cols) : NO_LEGEND
    right, below = shared.side == :right ? shared.width + GAP : OVERHANG, (shared.side == :below) * (shared.height + GAP)
    fig = Figure(; size=round.(Int, page .* PT), backgroundcolor=:white, fontsize=TEXT_PT * PT, fonts=(; regular=FONT),
                 figure_padding=(MARGIN, MARGIN + right, MARGIN + below, MARGIN + title_height) .* PT)
    _text!(fig.scene, page[1] / 2 * PT, (page[2] - MARGIN) * PT, heading; pt=TITLE_PT, align=(:center, :top), justification=:center)
    if !isempty(spec.message)
        _text!(fig.scene, page[1] / 2 * PT, page[2] / 2 * PT, wrap_text(spec.message, width); color=GREY, align=(:center, :center), justification=:center)
        return fig
    end
    shared.side == :right && _draw_legend!(fig.scene, shared, page[1] - MARGIN - shared.width, page[2] - MARGIN - title_height, lw)
    shared.side == :below && _draw_legend!(fig.scene, shared, (page[1] - shared.width) / 2, MARGIN + shared.height, lw)

    cell = ((width - right) / cols, (height - below) / rows)
    drawn = map(enumerate(panels)) do (i, p)
        where_ = fig[cld(i, cols), mod1(i, cols)] = GridLayout()
        ax = _axes!(where_, p, cell, theme, lw, length(panels) > 1)
        (; p, ax, where_)
    end
    colgap!(fig.layout, GAP * PT)
    rowgap!(fig.layout, GAP * PT)
    filter!(d -> !isempty(d.p) && d.p.heatmap === nothing, drawn)
    taken = [_data_points(d.ax, d.p) for d in drawn]
    shared_legend || _panel_legends!(fig, spec, drawn, taken, cell, theme, lw)
    for (d, points) in zip(drawn, taken), v in d.p.vlines
        isempty(v.label) || _vline_label!(d.ax, v, points)
    end
    return fig
end

"""
One legend per panel: in a corner without data if every panel has one, else all
beside (or below) their axes, so that no data is hidden and the axes stay equal.
"""
function _panel_legends!(fig, spec, drawn, taken, cell, theme, lw)
    entries = [_entries(spec, [d.p], theme) for d in drawn]
    all(isempty, entries) && return
    inside = [_arrange_inside(e, d.ax, points, lw) for (e, d, points) in zip(entries, drawn, taken)]
    if all(!isnothing, inside)
        for (d, points, (plan, corner)) in zip(drawn, taken, inside)
            plan.side == :none && continue
            x, y = (d.ax.scene.viewport[].origin ./ PT) .+ corner
            _draw_legend!(fig.scene, plan, x, y, lw)
            append!(points, _points_in(corner[1], corner[2] - plan.height, plan.width, plan.height))
        end
        return
    end
    main = plan_legend(argmax(length, entries), cell..., lw)
    plans = map(entries) do e
        isempty(e) && return NO_LEGEND
        tries = [_arrange(e, main.side, n, main.pt, main.side == :right ? 0.45cell[1] : cell[1], lw) for n in length(main.columns):-1:1]
        return tries[something(findfirst(p -> p.width <= cell[1], tries), end)]
    end
    for d in drawn   # the same reserved space everywhere
        main.side == :right ? (d.where_[1, 2] = GridLayout(; width=maximum(p.width for p in plans) * PT)) :
                              (d.where_[2, 1] = GridLayout(; height=maximum(p.height for p in plans) * PT))
        main.side == :right ? colgap!(d.where_, GAP * PT) : rowgap!(d.where_, GAP * PT)
    end
    for (d, points, plan) in zip(drawn, taken, plans)
        box = d.ax.scene.viewport[]
        (x, y), (w, h) = box.origin ./ PT, box.widths ./ PT
        if plan.side == :right
            _draw_legend!(fig.scene, plan, x + w + GAP, y + h, lw)
        elseif plan.side == :below
            labels = d.ax.layoutobservables.protrusions[]   # centred below the axes with their labels
            _draw_legend!(fig.scene, plan, x - labels.left / PT + max(0, (w + labels.left / PT - plan.width) / 2), y - labels.bottom / PT - GAP, lw)
        end
        empty!(points)
        append!(points, _data_points(d.ax, d.p))   # the axes have a new size
    end
end

# ---------------------------------------------------------------- free space in the axes
"""Points [pt, from the axes' lower left corner] along the panel's lines, about 2 pt apart."""
function _data_points(ax, panel)
    (w, h), limits = ax.scene.viewport[].widths ./ PT, ax.finallimits[]
    scaled = panel.log ? log10 : identity
    (x0, y0), (x1, y1) = minimum(limits), maximum(limits)
    place(x, y) = Point2f((x - x0) / (x1 - x0) * w, (scaled(y) - scaled(y0)) / (scaled(y1) - scaled(y0)) * h)
    out = Point2f[]
    for s in panel.series
        before = nothing
        for (x, y) in zip(s.x, _drawable(s.y, panel.log))
            here = isfinite(x) && isfinite(y) ? place(x, y) : nothing
            if here !== nothing
                n = s.lines && before !== nothing ? clamp(ceil(Int, hypot((here - before)...) / 2), 1, 500) : 1
                append!(out, n == 1 ? [here] : [before + (here - before) * (i / n) for i in 1:n])
            end
            before = here
        end
    end
    return out
end

_points_in(x, y, w, h) = [Point2f(a, b) for a in range(x, x + w; length=12) for b in range(y, y + h; length=12)]
_covered(points, x, y, w, h) = count(p -> x - 2 <= p[1] <= x + w + 2 && y - 2 <= p[2] <= y + h + 2, points)

"""(legend, top left corner) in a free corner of the axes, or `nothing` when there is none."""
function _arrange_inside(entries, ax, points, lw)
    isempty(entries) && return NO_LEGEND, (0.0, 0.0)
    w, h = ax.scene.viewport[].widths ./ PT
    for n in (1, 2)
        plan = _arrange(entries, :inside, n, TEXT_PT, 0.6w, lw)
        (plan.width > w - 8 || plan.height > h - 8) && continue
        for y in (h - 4, plan.height + 4), x in (w - plan.width - 4, 4.0, (w - plan.width) / 2)
            _covered(points, x, y - plan.height, plan.width, plan.height) == 0 && return plan, (x, y)
        end
    end
    return nothing
end

"""The rotated label of a marker line: beside it, in one or two lines, where it covers least data (best at the top left)."""
function _vline_label!(ax, v, points)
    w, h = ax.scene.viewport[].widths ./ PT
    x0, x1 = minimum(ax.finallimits[])[1], maximum(ax.finallimits[])[1]
    x = (v.x - x0) / (x1 - x0) * w
    places = NamedTuple[]
    for label in unique([wrap_text(v.label, h - 6), wrap_text(v.label, 0.6h)])
        thick, long = TEXT_PT * LINE_HEIGHT * n_lines(label), maximum(text_width(l) for l in split(label, '\n'))
        for left in (x - thick - 1.5, x + 1.5), y in range(h - long - 3, 3; length=5)
            0 <= left <= w - thick && push!(places, (; label, left, y, thick, long, covered=_covered(points, left, y, thick, long)))
        end
    end
    isempty(places) && return
    p = argmin(p -> p.covered, places)
    _text!(ax.scene, (p.left + p.thick / 2) * PT, (p.y + p.long / 2) * PT, p.label; color=NEUTRAL, rotation=π / 2, align=(:center, :center))
    append!(points, _points_in(p.left, p.y, p.thick, p.long))
end

# ---------------------------------------------------------------- one panel
"""Axes in the app's look."""
_axis(where_; kwargs...) =
    Axis(where_; titlesize=TITLE_PT * PT, titlefont=FONT, titlegap=3PT, xlabelsize=TEXT_PT * PT, ylabelsize=TEXT_PT * PT,
         xticklabelsize=TEXT_PT * PT, yticklabelsize=TEXT_PT * PT, xlabelpadding=2PT, ylabelpadding=3PT, xticklabelpad=1.5PT,
         yticklabelpad=2PT, spinewidth=0.6PT, xtickwidth=0.6PT, ytickwidth=0.6PT, xticksize=2.5PT, yticksize=2.5PT,
         xgridwidth=0.5PT, ygridwidth=0.5PT, xgridcolor=(:black, 0.12), ygridcolor=(:black, 0.12),
         yminorticksize=1.5PT, yminortickwidth=0.5PT, kwargs...)

"""Draw one panel in the grid cell `where_` of about `cell` points; returns its axes."""
function _axes!(where_, panel, cell, theme, lw, show_title)
    title = show_title ? wrap_text(panel.title, cell[1], TITLE_PT) : ""
    if isempty(panel)
        ax = _axis(where_[1, 1]; title)
        hidedecorations!(ax)
        hidespines!(ax)
        text!(ax, Point2f(0.5, 0.5); text=wrap_text(panel.empty_message, cell[1] - 8), space=:relative, fontsize=TEXT_PT * PT,
              font=_font(), color=GREY, align=(:center, :center), justification=:center)
        return ax
    end
    w, h = max.(cell .- LABELS_PT .- (0, isempty(title) ? 0 : TITLE_PT * LINE_HEIGHT * n_lines(title) + 3), 20.0)
    labels = (; title, xlabel=wrap_text(panel.x_label, cell[1]), ylabel=wrap_text(panel.y_label, h + 12))
    panel.heatmap === nothing || return _heatmap!(where_, panel.heatmap, w, h, labels)

    ys = Float64[v for s in panel.series for v in _drawable(s.y, panel.log) if isfinite(v)]
    x0, x1 = something(x_extent(panel), _around([v for s in panel.series for v in s.x if isfinite(v)]))
    pad = 0.02 * (x1 - x0)
    y0, y1 = panel.log ? _log_limits(ys) : _linear_limits(ys)
    ticks = panel.log ? log_ticks(y0, y1, clamp(floor(Int, h / 16), 2, 7)) : linear_ticks(y0, y1, clamp(floor(Int, h / 20), 2, 6))
    ax = _axis(where_[1, 1]; labels..., limits=((x0 - pad, x1 + pad), (y0, y1)), yscale=panel.log ? log10 : identity,
               xticks=linear_ticks(x0 - pad, x1 + pad, clamp(floor(Int, w / 28), 2, 7)), yticks=ticks,
               yminorticks=panel.log ? _minor_log_ticks(y0, y1) : Float64[], yminorticksvisible=panel.log)
    for b in panel.bands
        vspan!(ax, b.x0, b.x1; color=BAND_COLOUR)
    end
    for v in panel.vlines
        vlines!(ax, v.x; color=NEUTRAL, linewidth=0.8PT, linestyle=DASH[v.dash])
    end
    for s in panel.series
        _series!(ax, s, theme, lw, panel.log)
    end
    return ax
end

"""Values that can be drawn: NaN (a gap) for infinite values and, on log axes, for values <= 0."""
_drawable(y, log) = [isfinite(v) && (!log || v > 0) ? v : NaN for v in y]

function _series!(ax, s, theme, lw, log)
    colour, dash = resolve_style(s, theme)
    y = _drawable(s.y, log)
    ok = isfinite.(s.x) .& isfinite.(y)
    any(ok) || return
    s.lines && lines!(ax, s.x, y; color=colour, linewidth=lw * PT, linestyle=DASH[dash])
    # without markers, a single point between gaps would be invisible
    alone(i) = !get(ok, i - 1, false) && !get(ok, i + 1, false)
    shown = [i for i in findall(ok) if s.marker !== nothing || (s.lines && alone(i))]
    _markers!(ax, Point2f.(s.x[shown], y[shown]), something(s.marker, "circle"), colour, lw)
end

"""Markers: filled 2.5 pt (at least the line's width), open ones 4 pt with a coloured edge."""
function _markers!(scene, points, marker, colour, lw)
    isempty(points) && return
    open = endswith(marker, "-open")
    scatter!(scene, points; marker=startswith(marker, "square") ? Rect : Circle, markersize=(open ? 4.0 : max(2.5, 1.7lw)) * PT,
             color=open ? :transparent : colour, strokecolor=colour, strokewidth=(open ? max(0.6lw, 0.5) : 0.0) * PT)
end

"""Colour map with its colour bar. The bar is drawn as cells: Makie's own would be a raster image in SVG and PDF."""
function _heatmap!(where_, h, w, height, labels)
    values = filter(isfinite, vec(h.z))
    nx, ny = length(h.x), length(h.y)
    widest = maximum(text_width, h.x; init=0.0) + 4
    w -= 45   # the colour bar with its labels
    rotated = nx > 8 || nx * widest > w
    ax = _axis(where_[1, 1]; labels..., limits=((0.5, nx + 0.5), (0.5, ny + 0.5)), xgridvisible=false, ygridvisible=false,
               xticks=_some_ticks(h.x, (rotated ? 10.0 : widest) / w), xticklabelrotation=rotated ? π / 2 : 0.0,
               yticks=_some_ticks(h.y, 10.0 / height))
    if isempty(values)
        text!(ax, Point2f(0.5, 0.5); text="No values", space=:relative, fontsize=TEXT_PT * PT, font=_font(), color=GREY, align=(:center, :center))
        return ax
    end
    lo, hi = _around(values)
    heatmap!(ax, 0.5:1:nx+0.5, 0.5:1:ny+0.5, [isfinite(v) ? v : NaN for v in permutedims(h.z)]; colormap=:viridis, colorrange=(lo, hi),
             nan_color=:transparent)
    bar = _axis(where_[1, 2]; width=8PT, limits=((0, 1), (lo, hi)), yaxisposition=:right, ylabel=wrap_text(h.colourbar, height + 20),
                yticks=linear_ticks(lo, hi, clamp(floor(Int, height / 20), 2, 6)), xticksvisible=false, xticklabelsvisible=false,
                xgridvisible=false, ygridvisible=false)
    edges = range(lo, hi; length=129)
    heatmap!(bar, [0, 1], edges, reshape((edges[1:end-1] .+ edges[2:end]) ./ 2, 1, :); colormap=:viridis, colorrange=(lo, hi))
    colgap!(where_, GAP * PT)
    return ax
end

"""Ticks 1, 2, ... with the given texts; only every 2nd, 3rd, ... when each needs more than its `share` of the axis."""
function _some_ticks(texts, share)
    shown = 1:max(1, ceil(Int, length(texts) * share)):length(texts)
    return collect(Float64, shown), texts[shown]
end

# ---------------------------------------------------------------- limits and ticks
"""(smallest, largest) value, widened when they are equal; (0, 1) without values."""
function _around(values)
    isempty(values) && return 0.0, 1.0
    lo, hi = extrema(values)
    hi - lo > 1e-9 * max(abs(lo), abs(hi)) && return lo, hi
    half = lo == 0 ? 0.5 : 0.1 * abs(lo)
    return lo - half, hi + half
end

function _linear_limits(ys)
    lo, hi = _around(ys)
    pad = isempty(ys) ? 0.0 : 0.05 * (hi - lo)
    return lo - pad, hi + pad
end

function _log_limits(ys)
    isempty(ys) && return 0.1, 10.0
    lo, hi = extrema(ys)
    factor = max((hi / lo)^0.05, hi / lo < 1.5 ? 1.5 : 1.0)
    return lo / factor, hi * factor
end

"""At most `n` (but at least 2) round values from `lo` to `hi` in steps of 1, 2 or 5, and their texts."""
function linear_ticks(lo, hi, n)
    power = floor(Int, log10((hi - lo) / n)) - 1
    in_steps(step) = (ceil(Int, lo / step - 1e-9):floor(Int, hi / step + 1e-9)) .* step
    choices = [in_steps(m * exp10(e)) for e in power:power+3 for m in (1, 2, 5)]
    i = something(findfirst(v -> length(v) <= n, choices), length(choices))
    values = collect(length(choices[i]) < 2 && i > 1 ? choices[i-1] : choices[i])
    return values, tick_texts(values)
end

"""Texts with as many decimals as needed; powers of ten for very large and very small values."""
function tick_texts(values)
    largest = maximum(abs, values; init=0.0)
    largest == 0 && return Any["0" for _ in values]
    power = 1e-3 <= largest < 1e6 ? 0 : floor(Int, log10(largest))
    scaled = values ./ exp10(power)
    digits = something(findfirst(d -> all(v -> abs(round(v; digits=d) - v) < 1e-6 * largest / exp10(power), scaled), 0:6), 7) - 1
    return Any[v == 0 ? "0" : power == 0 ? _decimals(v, digits) : rich(_decimals(v, digits), "×10", superscript(_minus(string(power))))
               for v in scaled]
end

_minus(s) = replace(s, "-" => "−")
_decimals(v, digits) = _minus(digits == 0 ? string(round(Int, v)) : Base.Ryu.writefixed(Float64(v), digits))

"""At most about `n` powers of ten; with less than two of them in the range 1, 2, 5 steps, else round values."""
function log_ticks(lo, hi, n)
    powers = ceil(Int, log10(lo) - 1e-9):floor(Int, log10(hi) + 1e-9)
    if length(powers) >= 2
        step = cld(length(powers), n)
        shown = filter(e -> mod(e, step) == 0, powers)
        length(shown) < 2 && (shown = [first(powers), last(powers)])
        return exp10.(shown), Any[rich("10", superscript(_minus(string(e)))) for e in shown]
    end
    values = [m * exp10(e) for e in floor(Int, log10(lo)):ceil(Int, log10(hi)) for m in (1, 2, 5)]
    values = filter(v -> lo <= v <= hi, values)
    length(values) < 2 && return linear_ticks(lo, hi, 3)
    return values, Any[only(tick_texts([v])) for v in values]
end

"""2, 3, ..., 9 times each power of ten; over many decades only the powers."""
_minor_log_ticks(lo, hi) =
    log10(hi / lo) > 4 ? exp10.(ceil(Int, log10(lo)):floor(Int, log10(hi))) : [m * exp10(e) for e in floor(Int, log10(lo)):floor(Int, log10(hi)) for m in 2:9 if lo <= m * exp10(e) <= hi]

# ---------------------------------------------------------------- precompilation
"""Small plots that use every part of the renderer."""
function _example_specs()
    x = [300.0, 400.0, 450.0, 500.0]
    lines = [Series(; x, y=[1.0, 2.0, NaN, 4.0], name="a"), Series(; x, y=[0.1, 0.02, 3.0, 4.0], name="b", colour=9),
             Series(; x, y=[2.0, 2.0, 2.0, NaN], name="b (B)", colour=1, key="b", dash="dot", marker=nothing, legend=false),
             Series(; x, y=[3.0, NaN, 1.0, 1.0], name="m", colour=NEUTRAL, marker="square-open", lines=false, measured=true)]
    panel(; kwargs...) = Panel(; title="Gas", x_label="Temperature [°C]", y_label="Amount [mol]", series=lines, kwargs...)
    four(; kwargs...) = PlotSpec(; title="Amount in each phase · 240 bar", rows=2, cols=2, line_styles=[LineStyle("dash", "Result B")],
        panels=[panel(; vlines=[VLine(; x=390.0, label="removed ≥ 390 °C")], bands=[Band(; x0=300.0, x1=400.0, label="two results")], kwargs...),
                panel(; kwargs...), panel(; kwargs...), Panel(; title="Solid", empty_message="No solid at any point")])
    map_ = Panel(; x_label="Temperature [°C]", y_label="Pressure [bar]",
                 heatmap=Heatmap(; x=["300", "400"], y=["240", "300"], z=[1e-5 2e-5; 3e-5 NaN], colourbar="%"))
    return [four(), four(; log=true), PlotSpec(; title="T–P map", panels=[map_]),
            PlotSpec(; title="Total", panels=[Panel(; empty_message="No points")], message="No points")]
end

# the first plot of a session would otherwise take about ten seconds
@compile_workload begin
    for spec in _example_specs(), format in FORMATS, shared_legend in (true, false)
        render(spec, IOBuffer(); layout="grid", format, shared_legend, dpi=50)
    end
end

end # module HTGPlotFiles
