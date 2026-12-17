# Draws a PlotSpec on screen: the data and layout of a Plotly figure
# (Python: render_plotly in htg/plotrender.py, with plotly.py's subplots and
# its "plotly_white" template, written out here). StipplePlotly's component
# shows it. Plot files are drawn from the same spec by the package HTGPlotFiles.

const GREY_TEXT = "#757575"
const BAND_COLOUR = "#9e9e9e"
const PLOT_FONT = "Roboto, -apple-system, 'Helvetica Neue', Helvetica, Arial, sans-serif"
"""Space between the panels, as a share of the plot."""
const PANEL_GAP = (x=0.09, y=0.14)

_d(; kwargs...) = Dict{String,Any}(String(k) => v for (k, v) in kwargs)
"""JSON has no NaN: a gap is `null`."""
_gaps(v) = Any[isfinite(x) ? x : nothing for x in v]

"""Plotly's number of the axes of panel `i`: "" for the first, then "2", "3", ..."""
_axis(i) = i == 1 ? "" : string(i)

"""(x range, y range) of panel `i` as shares of the plot; the first row is at the top."""
function _domain(i, rows, cols)
    row, col = fldmod1(i, cols)
    w, h = (1 - PANEL_GAP.x * (cols - 1)) / cols, (1 - PANEL_GAP.y * (rows - 1)) / rows
    left, top = (col - 1) * (w + PANEL_GAP.x), 1 - (row - 1) * (h + PANEL_GAP.y)
    return [left, left + w], [top - h, top]
end

_centred(text, x, y, size) = _d(; text, x, y, xref="paper", yref="paper", showarrow=false, font=_d(; size, color=GREY_TEXT))

"""
    plotly_figure(spec, theme, line_width; view="") -> Dict("data" => traces, "layout" => layout)

One set of axes per panel; an empty panel shows its message. Plotly keeps the
user's zoom between figures with the same `view` text.
"""
function plotly_figure(spec::PlotSpecs.PlotSpec, theme="Default", line_width=2; view="")
    traces, shapes, notes = Any[], Any[], Any[]
    layout = _d(; title=_d(; text=spec.title, x=0.02, xanchor="left", font=_d(; size=16)), font=_d(; family=PLOT_FONT, size=12, color="#2a3f5f"),
                paper_bgcolor="white", plot_bgcolor="white", legend=_d(; font=_d(; size=11)), hovermode="closest",
                margin=_d(; l=60, r=20, t=length(spec.panels) > 1 ? 70 : 50, b=50), shapes, annotations=notes,
                uirevision=view, autosize=true)
    shown = Set{String}()
    for (i, panel) in enumerate(spec.panels)
        n = _axis(i)
        xd, yd = _domain(i, spec.rows, spec.cols)
        axis(title, anchor, domain) = _d(; title=_d(; text=title, standoff=8), anchor, domain, gridcolor="#e6eaf2", linecolor="#c8d0dd",
                                         zerolinecolor="#e6eaf2", ticks="", automargin=true)
        x = layout["xaxis$n"] = axis(panel.x_label, "y$n", xd)
        y = layout["yaxis$n"] = axis(panel.y_label, "x$n", yd)
        length(spec.panels) > 1 && push!(notes, _d(; text=panel.title, x=sum(xd) / 2, y=yd[2], xref="paper", yref="paper",
                                                   xanchor="center", yanchor="bottom", showarrow=false, font=_d(; size=14)))
        if isempty(panel)
            x["visible"] = y["visible"] = false
            push!(notes, _centred(panel.empty_message, sum(xd) / 2, sum(yd) / 2, 14))
            continue
        end
        if panel.heatmap !== nothing
            h = panel.heatmap
            x["type"] = y["type"] = "category"
            push!(traces, _d(; type="heatmap", x=h.x, y=h.y, z=[_gaps(r) for r in eachrow(h.z)], colorscale="Viridis", xaxis="x$n", yaxis="y$n",
                             colorbar=_d(; title=_d(; text=h.colourbar)), hoverongaps=false, hovertemplate="%{x}, %{y}<br>%{z:.4g}<extra></extra>"))
            continue
        end
        for b in panel.bands
            push!(shapes, _d(; type="rect", xref="x$n", yref="y$n domain", x0=b.x0, x1=b.x1, y0=0, y1=1, fillcolor=BAND_COLOUR, opacity=0.15,
                             line=_d(; width=0), layer="below"))
        end
        for s in panel.series
            colour, dash = PlotSpecs.resolve_style(s, theme)
            key = isempty(s.key) ? s.name : s.key
            show = s.legend && !(key in shown)
            show && push!(shown, key)
            marker = _d(; color=colour, size=s.measured || s.marker == "circle-open" ? 8 : 5)
            s.marker === nothing || (marker["symbol"] = s.marker)
            # Plotly draws no legend entry for a trace without points
            xs, ys = isempty(s.x) ? (Any[nothing], Any[nothing]) : (s.x, _gaps(s.y))
            push!(traces, _d(; type="scatter", x=xs, y=ys, name=s.name, legendgroup=key, showlegend=show, connectgaps=false, marker,
                             mode=s.lines && s.marker !== nothing ? "lines+markers" : s.lines ? "lines" : "markers", xaxis="x$n", yaxis="y$n",
                             line=_d(; color=colour, dash, width=line_width), hovertemplate="$(s.name)<br>%{x:.6g}<br>%{y:.4g}<extra></extra>"))
        end
        for v in panel.vlines
            push!(shapes, _d(; type="line", xref="x$n", yref="y$n domain", x0=v.x, x1=v.x, y0=0, y1=1,
                             line=_d(; color=PlotSpecs.NEUTRAL, width=1, dash=v.dash)))
            push!(notes, _d(; text=v.label, x=v.x, y=1, xref="x$n", yref="y$n domain", xanchor="right", yanchor="top", showarrow=false,
                            font=_d(; size=11, color=PlotSpecs.NEUTRAL)))
        end
        # the whole grid, also where the values are gaps
        extent = PlotSpecs.x_extent(panel)
        extent === nothing || (pad = 0.03 * (extent[2] - extent[1]); x["range"] = [extent[1] - pad, extent[2] + pad])
        panel.log && (y["type"] = "log"; y["exponentformat"] = "power")
    end
    for label in unique(b.label for p in spec.panels for b in p.bands if !isempty(b.label))
        push!(traces, _d(; type="scatter", x=Any[nothing], y=Any[nothing], mode="markers", name=label, legendgroup="line styles",
                         marker=_d(; symbol="square", size=14, color=BAND_COLOUR, opacity=0.3)))
    end
    for style in spec.line_styles
        push!(traces, _d(; type="scatter", x=Any[nothing], y=Any[nothing], mode="lines", name=style.label, legendgroup="line styles",
                         line=_d(; color=PlotSpecs.NEUTRAL, dash=style.dash, width=line_width)))
    end
    return Dict{String,Any}("data" => traces, "layout" => layout)
end

"""Before a run is chosen: no axes."""
empty_figure() = Dict{String,Any}("data" => Any[], "layout" => _d(; xaxis=_d(; visible=false), yaxis=_d(; visible=false),
                                                                  paper_bgcolor="white", plot_bgcolor="white"))
