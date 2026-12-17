"""Python's plot specifications of saved runs, for crosscheck_plots.jl.

    uv run python julia/HTGEquilibrium/test/dump_plots.py RUN_FOLDER ... > specs.json
"""
import json
import math
import sys

from htg import plotbuild as pb
from htg import quantities as q
from htg.gui.multiple_results import results_at
from htg.gui.results_tab import run_cutoff, run_feed_fractions, run_measured, unit_options
from htg.gui.runs import load_saved
from htg.plotspec import compare_results


def clean(v):
    return None if isinstance(v, float) and math.isnan(v) else v


def dump(spec):
    return {'title': spec.title, 'message': spec.message, 'rows': spec.rows, 'cols': spec.cols, 'panels': [{
        'title': p.title, 'x_label': p.x_label, 'y_label': p.y_label, 'log': p.log, 'empty': p.empty_message, 'key': p.key,
        'vlines': [[v.x, v.label] for v in p.vlines], 'bands': [[b.x0, b.x1] for b in p.bands],
        'heatmap': None if p.heatmap is None else {'x': p.heatmap.x, 'y': p.heatmap.y, 'colourbar': p.heatmap.colourbar,
                                                   'z': [[clean(v) for v in row] for row in p.heatmap.z]},
        'series': [{'x': [float(v) for v in s.x], 'y': [clean(float(v)) for v in s.y], 'name': s.name, 'colour': s.colour,
                    'key': s.key, 'marker': s.marker, 'lines': s.lines, 'legend': s.legend, 'dash': s.dash} for s in p.series],
    } for p in spec.panels], 'line_styles': [[s.dash, s.label] for s in spec.line_styles]}


def compare(kind, tables, options):
    """Every result of the run drawn together (as ResultsTab.decorate does with everything ticked), or None.

    As in Julia, only results with a point in the plot, and no shaded ranges without a width.
    """
    points = {}
    for point in tables.flagged_points:
        for label in results_at(tables.alternatives, point):
            if label != 'A':
                points.setdefault(label, []).append(point)
    flagged = {label: x for label in sorted(points) if (x := pb.flagged_x(points[label], tables, options))}
    if not flagged:
        return None
    others = {label: pb.build_plot(kind, tables.with_choices({p: label for p in points[label]}), options) for label in flagged}
    spec = compare_results(pb.build_plot(kind, tables.with_choices({}), options), others, flagged,
                           descriptions={'A': 'lowest Gibbs energy'})
    for panel in spec.panels:
        panel.bands = [b for b in panel.bands if b.x1 > b.x0]
    return spec


out = []
for folder in sys.argv[1:]:
    tables = load_saved(folder)
    s_a = run_feed_fractions(tables)
    s, a = s_a if s_a is not None else (None, 0.0)
    common = {'s': s, 'a': a, 'cutoff_C': run_cutoff(tables), 'measured': run_measured(tables)}
    last = {'T': q.grid_values(tables.summary, 'P_bar')[-1], 'P': q.grid_values(tables.summary, 'T_C')[-1]}
    plots = []
    for kind in pb.PLOTS:
        for x_axis in ('T', 'P'):
            for t_unit, p_unit, choices in (
                    ('C', 'bar', {}),
                    ('K', 'MPa', {'amount': 'g', 'basis': 'total' if s is not None else 'daf', 'log': True,
                                  'include_water': True, 'composition': 'mass', 'fixed': last[x_axis]}),
                    ('C', 'Pa', {'basis': 'daf', 'exclude_water': True, 'map_item': 'carbon:gas'})):
                if 'Pa' == p_unit and kind == 'map':
                    species = [k for k in pb.map_items(tables) if k.startswith('species:')]
                    choices = {**choices, 'map_item': species[0]}
                options = unit_options(t_unit, p_unit, x_axis=x_axis, **common, **choices)
                plot = {'kind': kind, 'x_axis': x_axis, 't_unit': t_unit, 'p_unit': p_unit, 'choices': choices}
                plots.append({**plot, 'compare': False, 'spec': dump(pb.build_plot(kind, tables, options))})
                compared = compare(kind, tables, options) if kind != 'map' else None
                if compared is not None:
                    plots.append({**plot, 'compare': True, 'spec': dump(compared)})
    out.append({'folder': folder, 's': s, 'a': a, 'map_items': pb.map_items(tables),
                'colours': pb.run_colours(tables.species), 'choices': pb.species_choices(tables.species), 'plots': plots})
json.dump(out, sys.stdout)
