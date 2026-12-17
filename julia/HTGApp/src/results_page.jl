# The Results tab on the page (Python: gui/results_tab.py, the NiceGUI part).
# The tab itself is the ResultsTab (results_tab.jl), one per page (client). The
# page shows these fields of the model:
#
#   results_view     the settings panel, banner and plot header
#   results_figure   the Plotly figure
#   results_table    one page of the open table
#   results_save     the "Save plot" dialog; results_texts: its typed fields
#                    (sent only when the server changes them); results_preview
#   results_multi    the dialog of the points with more than one result
#
# Every change in the page is one event `results_op` {op, args}. A task of the
# page's own, on a computing thread, handles them in order, and only when no
# event is waiting does it draw and send: quick clicks and typing give one new
# plot, not one per click.

mutable struct ResultsPage
    tab::ResultsTab
    queue::Channel{Any}
end

"""The Results tab of each connected page, keyed by identity (see `CASE_PAGES`)."""
const RESULTS_PAGES = IdDict{Any,ResultsPage}()
const RESULTS_PAGES_LOCK = ReentrantLock()

"""A page connected: its Results tab, and the task that handles its events."""
function results_start!(model)
    STATE[] === nothing && return nothing
    page = ResultsPage(ResultsTab(STATE[]), Channel{Any}(Inf))
    old = lock(RESULTS_PAGES_LOCK) do
        old = get(RESULTS_PAGES, model, nothing)
        RESULTS_PAGES[model] = page
        old
    end
    old === nothing || close(old.queue)
    errormonitor(Threads.@spawn :default begin
        for event in page.queue
            results_event!(model, page.tab, event)
            isready(page.queue) || push_results!(model, page.tab)
        end
    end)
    # While the tab is open: new runs, and new points of a running one.
    errormonitor(Threads.@spawn :default begin
        while isopen(page.queue) && model.isready[] && Stipple.isconnected(model) !== false
            model.tab[] == "results" && !page.tab.saving && !page.tab.choosing && !isready(page.queue) && results_enqueue!(model, Dict("op" => "follow"))
            sleep(FOLLOW_PERIOD)
        end
        results_stop!(model, page)
    end)
    return page
end

function results_stop!(model, page)
    lock(RESULTS_PAGES_LOCK) do
        get(RESULTS_PAGES, model, nothing) === page && delete!(RESULTS_PAGES, model)
    end
    close(page.queue)
    return nothing
end

function results_enqueue!(model, event)
    page = lock(() -> get(RESULTS_PAGES, model, nothing), RESULTS_PAGES_LOCK)
    if page === nothing || !isopen(page.queue)
        Stipple.isconnected(model) === false && return nothing
        page = results_start!(model)
        page === nothing && return nothing
    end
    put!(page.queue, event)
    return nothing
end

"""Show a source ("live:<run id>") on the Results tab and open it (a run's Results button)."""
function show_results!(model, source)
    results_enqueue!(model, Dict("op" => "source", "args" => [source]))
    model.tab[] = "results"
    return nothing
end

"""Draw the plot and send what changed."""
function push_results!(model, tab::ResultsTab)
    try
        # the tab as it is when a dialog is open: the plot is drawn again when it closes
        if !tab.saving && !tab.choosing
            draw!(tab)
            _push!(model.results_figure, figure(tab))
            _push!(model.results_table, table_view(tab))
        end
        _push!(model.results_view, results_view(tab))
        _push!(model.results_multi, results_dialog_view(tab))
        if tab.texts_changed
            model.results_texts[] = Dict{String,Any}(tab.texts)
            tab.texts_changed = false
        end
        _push!(model.results_save, save_view(tab))
        if tab.saving && save_view(tab)["ok"]
            _push!(model.results_preview, preview!(tab))   # the first one loads CairoMakie
            _push!(model.results_save, save_view(tab))
        end
        for (text, type) in tab.notifications
            notify(model, text, Symbol(type); multiLine=type == "negative")
        end
        empty!(tab.notifications)
    catch exc
        exc isa InterruptException && rethrow()
        @error "The Results tab could not be updated" exception = (exc, catch_backtrace())
    end
    return nothing
end
_push!(field, value) = isequal(field[], value) || (field[] = value)

# ---------------------------------------------------------------- events
"""One event of the Results tab: {op, args}."""
function results_event!(model, tab::ResultsTab, event)
    op = string(get(event, "op", ""))
    a = Any[get(event, "args", Any[])...]
    try
        if op == "follow"
            follow!(tab)
        elseif op == "source"
            refresh_sources!(tab)
            select_source!(tab, a[1])
        elseif op == "refresh"
            refresh_sources!(tab)
            tab.source === nothing || read_run!(tab)
        elseif op == "set"
            choose!(tab, Symbol(a[1]), a[2])
        elseif op == "species"
            tick!(tab, a[1], a[2])
        elseif op == "largest"
            tab.selected = nothing
        elseif op == "none"
            tab.selected = String[]
        elseif op == "multi_open"
            open_results!(tab)
        elseif op == "multi_close"
            close_results!(tab)
        elseif op == "multi_point"
            pick_point!(tab, a[1])
        elseif op == "multi_use"
            use_result!(tab, a[1])
        elseif op == "multi_lowest"
            use_lowest!(tab)
        elseif op == "multi_show"
            show_result!(tab, a[1], a[2])
        elseif op == "multi_apply"
            apply_results!(tab)
        elseif op == "multi_compare"
            start_comparing!(tab)
        elseif op == "multi_stop"
            stop_comparing!(tab)
        elseif op == "table_page"
            turn_page!(tab, a[1])
        elseif op == "download"
            tab.tables === nothing || save_bytes!(model, tables_zip(tab.tables), "$(stem(tab))_tables.zip")
        elseif op == "save_open"
            model.results_preview[] = ""
            open_save!(tab)
        elseif op == "save_close"
            tab.saving = false
        elseif op == "save_layout"
            choose_layout!(tab, a[1])
        elseif op == "save_set"
            a[1] == "format" && a[2] in PS.FORMATS && (tab.format = a[2])
            a[1] == "shared_legend" && (tab.shared_legend = a[2] === true)
            a[1] == "panel" && (tab.panel = Int(a[2]))
        elseif op == "save_text"
            haskey(tab.texts, a[1]) && (tab.texts[a[1]] = string(something(a[2], "")))
        elseif op == "save"
            file = plot_file!(tab)
            file === nothing || save_bytes!(model, file...; done=() -> results_enqueue!(model, Dict("op" => "save_close")))
        else
            @warn "Unknown Results tab event" op
        end
    catch exc
        exc isa InterruptException && rethrow()
        @error "The Results tab could not do this ($op)" exception = (exc, catch_backtrace())
        notify!(tab, "Something went wrong: $(one_line(exc))", "negative")
    end
    return nothing
end

# ---------------------------------------------------------------- saving files
const FILE_TYPES = Dict("png" => "PNG image", "svg" => "SVG image", "pdf" => "PDF document", "zip" => "ZIP archive", "csv" => "CSV table")
"""Files waiting for the browser to fetch them, {token => (bytes, file name)} (browser mode)."""
const DOWNLOADS = Dict{String,Tuple{Vector{UInt8},String}}()
const DOWNLOADS_LOCK = ReentrantLock()
const DOWNLOAD_ROUTE = "/htg/download"

"""
Save `data` with the window's save dialog, or as a download in the browser
(Python: gui/common.py save_bytes). `done()` is called once it is saved, not
when the user cancels.
"""
function save_bytes!(model, data, filename; done=() -> nothing)
    if NATIVE_SAVE[] === nothing
        token = bytes2hex(rand(Random.RandomDevice(), UInt8, 16))
        lock(() -> DOWNLOADS[token] = (data, filename), DOWNLOADS_LOCK)
        Base.run(model, "this.htgDownload('$DOWNLOAD_ROUTE/$token')")
        done()
        return nothing
    end
    errormonitor(@async begin   # the dialog waits for the user
        type = lowercase(lstrip(splitext(filename)[2], '.'))
        path = save_dialog(Dict("title" => "Save file", "defaultPath" => filename,
                                "filters" => [Dict("name" => get(FILE_TYPES, type, "File"), "extensions" => [type])]))
        if path !== nothing
            path = isempty(splitext(path)[2]) ? "$path.$type" : path
            try
                write(path, data)
                notify(model, "Saved $path")
                done()
            catch exc
                exc isa InterruptException && rethrow()
                notify(model, "Could not save $path: $(one_line(exc))", :negative; multiLine=true)
            end
        end
    end)
    return nothing
end

"""The route a browser fetches a file from, once."""
function register_downloads()
    route("$DOWNLOAD_ROUTE/:token") do
        file = lock(() -> pop!(DOWNLOADS, string(Genie.Router.params(:token)), nothing), DOWNLOADS_LOCK)
        file === nothing && return Genie.Router.HTTP.Response(404, "This file is no longer available.")
        data, name = file
        Genie.Router.HTTP.Response(200, ["Content-Type" => "application/octet-stream",
                                         "Content-Disposition" => "attachment; filename*=UTF-8''$(Genie.Router.HTTP.escapeuri(name))"], data)
    end
end

# ---------------------------------------------------------------- the template
_rset(field) = "v => resultsOp('set', '$field', v)"

"""A q-btn-toggle of the settings panel. `options` is a JavaScript expression."""
_rtoggle(field, options; value="results_view.$field", set=field, disable="false", mark="results-$field") =
    """<q-btn-toggle :model-value="$value" @update:model-value="$(_rset(set))" :options="$options" :disable="$disable" dense no-caps """ *
    """toggle-color="primary" data-mark="$mark"></q-btn-toggle>"""

_rcheck(field, label; disable="false") =
    """<q-checkbox :model-value="!!results_view.$field" @update:model-value="$(_rset(field))" label="$(_attr(label))" :disable="$disable" """ *
    """dense data-mark="results-$field"></q-checkbox>"""

"""A radio group; `reason` (an expression) is the tooltip that says why an option is disabled."""
_rradio(field, options, reason; disable="false") =
    """<div><q-option-group :model-value="results_view.$field" @update:model-value="$(_rset(field))" :options="$options" :disable="$disable" """ *
    """type="radio" dense data-mark="results-$field"></q-option-group><q-tooltip v-if="$reason">{{ $reason }}</q-tooltip></div>"""

_rheading(text) = """<div class="text-weight-medium q-mt-sm">$(_attr(text))</div>"""

_swatch(colour, dash) = """<span class="htg-swatch" :style="{borderTopColor: $colour, borderTopStyle: {dash: 'dashed', dot: 'dotted'}[$dash] || 'solid'}"></span>"""

function _results_settings()
    js(dict) = _attr(JSON.json([Dict("value" => k, "label" => v) for (k, v) in dict]))
    """
<q-card class="htg-card htg-results-settings">
  <div class="row items-end no-wrap htg-gap4 htg-full">
    <q-select :model-value="results_view.source" @update:model-value="v => resultsOp('source', v)" :options="results_filtered.sources || results_view.sources"
       @filter="(val, update) => resultsFilter(val, update, 'sources')" use-input fill-input hide-selected input-debounce="0"
       emit-value map-options label="Run" class="col-grow" data-mark="results-source"></q-select>
    <q-btn flat round dense color="primary" icon="refresh" @click="resultsOp('refresh')" data-mark="results-refresh"><q-tooltip>Read the runs again</q-tooltip></q-btn>
  </div>
  <div class="text-caption text-grey-7" data-mark="results-status">{{ results_view.status }}</div>
  $(_rheading("Plot"))
  $(_rradio("kind", "results_view.kinds", "results_view.kind_reason"))
  <q-select v-if="results_view.kind == 'map'" :model-value="results_view.map_item" @update:model-value="$(_rset("map_item"))"
     :options="results_filtered.map_items || results_view.map_items" @filter="(val, update) => resultsFilter(val, update, 'map_items')"
     use-input fill-input hide-selected input-debounce="0" emit-value map-options label="Map quantity" class="htg-full" data-mark="results-map_item"></q-select>
  <template v-if="results_view.amounts_used">
    $(_rheading("Amount as"))
    $(_rtoggle("amount", js(Q.AMOUNTS)))
    <div class="text-caption">per kg of</div>
    $(_rradio("basis", "results_view.bases", "results_view.basis_reason"))
  </template>
  <template v-if="results_view.kind == 'gas'">
    $(_rheading("Composition in"))
    $(_rtoggle("composition", js(COMPOSITIONS)))
    $(_rcheck("exclude_water", "Exclude water (dry gas)"))
  </template>
  <template v-if="results_view.kind != 'map'">
    $(_rheading("x axis"))
    <div class="row items-center htg-gap8 htg-full">
      $(_rtoggle("x_axis", js(X_AXES)))
      $(_rtoggle("x_unit", "results_view.x_units"; set="unit"))
    </div>
    <div class="row items-end no-wrap htg-gap8 htg-full">
      <q-select :model-value="results_view.fixed" @update:model-value="$(_rset("fixed"))" :options="results_view.fixed_values" emit-value map-options
         :label="results_view.fixed_label" class="col-grow" data-mark="results-fixed"></q-select>
      $(_rtoggle("fixed_unit", "results_view.fixed_units"; set="unit"))
    </div>
    $(_rcheck("log", "Log scale"))
  </template>
  <template v-else>
    $(_rheading("Units"))
    <div class="row items-center htg-gap8 htg-full">
      $(_rtoggle("x_unit", "results_view.x_units"; set="unit"))
      $(_rtoggle("fixed_unit", "results_view.fixed_units"; set="unit"))
    </div>
  </template>
  <div v-if="results_view.species_plot" class="column no-wrap htg-gap4 htg-full" data-mark="results-species-box">
    $(_rheading("Species"))
    <div class="row items-center no-wrap htg-gap8 htg-full">
      <q-btn outline dense no-caps color="primary" label="Largest $(PB.LARGEST)" no-wrap class="q-px-sm htg-nowrap" @click="resultsOp('largest')" data-mark="results-largest"></q-btn>
      <q-btn outline dense no-caps color="primary" label="None" no-wrap class="q-px-sm htg-nowrap" @click="resultsOp('none')" data-mark="results-none"></q-btn>
      <q-input v-model="results_species_filter" label="Filter" dense clearable class="col-grow" data-mark="results-filter"></q-input>
    </div>
    $(_rcheck("include_water", "water"; disable="results_view.kind == 'gas' && results_view.exclude_water"))
    <div class="htg-species">
      <div v-for="s in resultsSpecies()" :key="s.name" class="row items-center no-wrap htg-gap4" :data-species="s.name">
        <q-checkbox :model-value="s.on" @update:model-value="v => resultsOp('species', s.name, v)" :label="s.name" dense></q-checkbox>
        $(_swatch("s.colour", "s.dash"))
      </div>
      <div v-if="!resultsSpecies().length" class="text-caption text-grey-7">{{ results_species_filter ? 'No species match.' : 'No species.' }}</div>
    </div>
  </div>
</q-card>"""
end

function _results_plot()
    themes = _attr(JSON.json([Dict("value" => k, "label" => v) for (k, v) in PS.THEME_LABELS]))
    widths = _attr(JSON.json([Dict("value" => w, "label" => "$w px") for w in PS.LINE_WIDTHS]))
    """
<q-card class="htg-card htg-full">
  <div class="row items-center htg-gap8 htg-full">
    <div class="text-grey-7" data-mark="results-message">{{ results_view.message }}</div>
    <q-space></q-space>
    <q-select :model-value="results_view.theme" @update:model-value="$(_rset("theme"))" :options="$themes" emit-value map-options label="Colours" class="htg-w40"
       data-mark="results-theme"></q-select>
    <div class="row no-wrap" data-mark="results-palette"><span v-for="c in results_view.palette" class="htg-colour" :style="{background: c}"></span></div>
    <q-select :model-value="results_view.line_width" @update:model-value="$(_rset("line_width"))" :options="$widths" emit-value map-options label="Line" class="htg-w24"
       data-mark="results-line_width"></q-select>
    <q-btn outline no-caps color="primary" icon="save" label="Save plot…" :disable="!results_view.can_save" @click="resultsOp('save_open')" data-mark="results-save"></q-btn>
  </div>
  <div :class="results_view.tall ? 'htg-plot htg-plot-tall' : 'htg-plot'" data-mark="results-plot">
    <plotly :data="results_figure.data" :layout="results_figure.layout" :config="$(_attr(JSON.json(PLOT_CONFIG)))" class="htg-plot-fill"></plotly>
  </div>
</q-card>"""
end

# No "Download plot as PNG" in Plotly's own bar: "Save plot…" does that, at a chosen size.
const PLOT_CONFIG = Dict("displaylogo" => false, "responsive" => false, "modeBarButtonsToRemove" => ["toImage", "select2d", "lasso2d"])

function _results_tables()
    tabs = join("""<q-tab name="$k" label="$v" no-caps></q-tab>""" for (k, v) in RESULT_TABLES)
    """
<q-card class="htg-card htg-full">
  <div class="row items-center htg-full">
    <div class="text-subtitle1 text-weight-medium">Tables</div>
    <q-space></q-space>
    <q-btn flat dense no-caps color="primary" icon="download" label="Download all as CSV" :disable="!results_view.has_run" @click="resultsOp('download')"
       data-mark="results-download"><q-tooltip>One ZIP file with summary.csv, species.csv and phases.csv</q-tooltip></q-btn>
  </div>
  <q-tabs :model-value="results_table.table" @update:model-value="$(_rset("table"))" dense align="left" active-color="primary" data-mark="results-tabs">$tabs</q-tabs>
  <q-table :rows="results_table.rows || []" :columns="results_table.columns || []" row-key="_row" dense flat bordered binary-state-sort class="htg-full"
     :pagination="results_table.pagination" :rows-per-page-options="[$(join(ROWS_PER_PAGE, ", "))]"
     @request="p => resultsOp('table_page', p.pagination)" data-mark="results-table"></q-table>
</q-card>"""
end

function _results_save()
    text(key, label) = """<q-input :model-value="results_texts.$key" @update:model-value="v => { results_texts.$key = v; resultsOp('save_text', '$key', v) }" """ *
                       """label="$label" dense class="htg-w32" data-key="save.$key"></q-input>"""
    set(field) = """@update:model-value="v => resultsOp('save_set', '$field', v)" """
    formats = _attr(JSON.json([Dict("value" => f, "label" => f) for f in PS.FORMATS]))
    """
<q-dialog :model-value="!!results_save.open" @update:model-value="v => v || resultsOp('save_close')">
  <q-card class="htg-card" style="width: 56rem; max-width: 100%" data-mark="save-dialog">
    <div class="text-h6">Save plot</div>
    <div class="row no-wrap items-start htg-gap24 htg-full">
      <div class="column htg-gap8 htg-w80" style="flex-shrink: 0">
        <div class="text-weight-medium">Layout</div>
        <q-option-group :model-value="results_save.layout" @update:model-value="v => resultsOp('save_layout', v)" :options="results_save.layouts" type="radio" dense
           data-mark="save-layout"></q-option-group>
        <div v-if="results_save.caption" class="text-caption text-grey-7" data-mark="save-caption">{{ results_save.caption }}</div>
        <q-select v-if="(results_save.panels || []).length > 1" :model-value="results_save.panel" $(set("panel")) :options="results_save.panels" emit-value map-options
           label="Panel" class="htg-full" data-mark="save-panel"></q-select>
        <div class="text-weight-medium">Format</div>
        <div><q-btn-toggle :model-value="results_save.format" $(set("format")) :options="$formats" toggle-color="primary" no-caps dense data-mark="save-format"></q-btn-toggle></div>
        <div class="row no-wrap htg-gap8">$(text("width", "Width [mm]"))$(text("height", "Height [mm]"))</div>
        <div v-if="results_save.format == 'PNG'">$(text("dpi", "Resolution [dpi]"))</div>
        <q-checkbox :model-value="!!results_save.shared_legend" $(set("shared_legend")) label="One shared legend" dense data-mark="save-shared_legend"></q-checkbox>
      </div>
      <div class="column items-center htg-gap8 col-grow">
        <img v-if="results_preview" :src="results_preview" class="htg-preview" alt="Preview" data-mark="save-preview">
        <div v-else-if="results_save.ok && !results_save.problem" class="row items-center htg-gap8 text-grey-7"><q-spinner size="sm"></q-spinner>Drawing the preview. The first one takes longer.</div>
        <div class="text-body2" data-mark="save-summary">{{ results_save.summary }}</div>
        <div class="text-negative text-caption" data-mark="save-problem">{{ results_save.problem }}</div>
      </div>
    </div>
    <div class="row justify-end htg-gap8 htg-full">
      <q-btn flat no-caps color="primary" label="Cancel" @click="resultsOp('save_close')" data-mark="save-cancel"></q-btn>
      <q-btn no-caps color="primary" icon="save" label="Save…" :disable="!results_save.ok" @click="resultsOp('save')" data-mark="save-ok"></q-btn>
    </div>
  </q-card>
</q-dialog>"""
end

"""The banner above the plot: points with more than one result, or comparison mode."""
_results_banner() = """
<div v-if="results_view.banner" class="row items-center no-wrap bg-amber-1 q-pa-sm rounded-borders htg-full htg-gap8" data-mark="results-banner">
  <q-icon name="info" color="warning" size="sm"></q-icon>
  <div class="text-body2 col-grow htg-shrink">{{ results_view.banner }}</div>
  <q-btn flat dense no-caps no-wrap color="primary" :label="results_view.comparing ? 'Change' : 'Compare them'" @click="resultsOp('multi_open')" data-mark="multi-open"></q-btn>
  <q-btn v-if="results_view.comparing" flat dense no-caps no-wrap color="primary" label="Stop comparing" @click="resultsOp('multi_stop')" data-mark="multi-stop"></q-btn>
</div>"""

"""The dialog of the points with more than one result."""
function _results_multi()
    heads = join("<th class=\"text-$(side)\">$(_attr(h))</th>" for (h, side) in (
        "Result" => "left", "Gibbs energy [kJ / mol C]" => "right", "Above lowest [J / mol C]" => "right", "Gas carbon [%]" => "right",
        "Starts that found it" => "right", "Use in plots and tables" => "center", "Show when comparing" => "center"))
    """
<q-dialog :model-value="!!results_multi.open" @update:model-value="v => v || resultsOp('multi_close')">
  <q-card class="htg-card" style="width: 64rem; max-width: 100%" data-mark="multi-dialog">
    <div class="text-h6">$(_attr(MULTI_TITLE))</div>
    <div class="text-body2 text-grey-8">$(_attr(MULTI_CAPTION))</div>
    <div class="row no-wrap items-start htg-gap16 htg-full">
      <q-virtual-scroll :items="results_multi.points || []" separator class="rounded-borders htg-points" v-slot="{ item }" data-mark="multi-points">
        <q-item :key="item.value" clickable dense :active="item.value == results_multi.point" active-class="bg-blue-1 text-black text-weight-medium"
           @click="resultsOp('multi_point', item.value)" :data-point="item.value">
          <q-item-section>{{ item.label }}</q-item-section>
          <q-item-section v-if="item.used != 'A'" side class="text-caption">uses {{ item.used }}</q-item-section>
        </q-item>
      </q-virtual-scroll>
      <div class="column htg-gap8 col-grow htg-shrink">
        <div class="htg-full htg-wrap-heads" data-mark="multi-results">$(_table("""
          <thead><tr>$heads</tr></thead>
          <tbody><tr v-for="r in results_multi.results || []" :key="r.label" :data-result="r.label">
            <td class="text-weight-medium">{{ r.label }}</td><td class="text-right">{{ r.gibbs }}</td><td class="text-right">{{ r.above }}</td><td class="text-right">{{ r.gas }}</td>
            <td class="text-right"><span :class="r.starts ? 'htg-hint' : ''">{{ r.n_starts }}<q-tooltip v-if="r.starts">{{ r.starts }}</q-tooltip></span></td>
            <td class="text-center"><q-radio :model-value="results_multi.used" :val="r.label" @update:model-value="v => resultsOp('multi_use', v)" dense
               :aria-label="'Use result ' + r.label"></q-radio></td>
            <td class="text-center"><q-checkbox :model-value="r.shown" @update:model-value="v => resultsOp('multi_show', r.label, v)" :disable="r.label == 'A'" dense
               :aria-label="'Show result ' + r.label + ' when comparing'"><q-tooltip v-if="r.label == 'A'">Result A is always drawn.</q-tooltip></q-checkbox></td>
          </tr></tbody>
        """))</div>
        <div class="text-weight-medium q-mt-sm">Largest differences [{{ results_multi.unit }}]</div>
        <div v-if="(results_multi.differences || []).length" data-mark="multi-differences" class="htg-differences">$(_table("""
          <thead><tr><th class="text-left">Species</th><th v-for="r in results_multi.results" class="text-right">{{ r.label }}</th></tr></thead>
          <tbody><tr v-for="d in results_multi.differences" :key="d.name"><td>{{ d.name }}</td><td v-for="v in d.values" class="text-right">{{ v }}</td></tr></tbody>
        """))</div>
        <div v-else class="text-caption text-grey-7">The amounts are the same.</div>
      </div>
    </div>
    <div class="row items-center htg-gap8 htg-full">
      <q-btn flat no-caps color="primary" label="Use A at every point" :disable="!results_multi.others" @click="resultsOp('multi_lowest')" data-mark="multi-lowest"></q-btn>
      <q-space></q-space>
      <div v-if="results_multi.changed" class="text-caption text-grey-8" data-mark="multi-changed">The choices are not applied yet.</div>
      <q-btn flat no-caps color="primary" label="Close" @click="resultsOp('multi_close')" data-mark="multi-close"></q-btn>
      <q-btn outline no-caps color="primary" label="Compare in plots" @click="resultsOp('multi_compare')" data-mark="multi-compare"></q-btn>
      <q-btn no-caps color="primary" label="Apply choices" :disable="!results_multi.changed" @click="resultsOp('multi_apply')" data-mark="multi-apply"></q-btn>
    </div>
  </q-card>
</q-dialog>"""
end

"""The Results tab (the panel's content)."""
results_tab_html() = """
<div v-if="results_view.ready" class="row no-wrap items-start htg-gap16 htg-full htg-results" data-mark="results-tab">
$(_results_settings())
<div class="column htg-gap12 htg-results-main">
  $(_results_banner())
  $(_results_plot())
  $(_results_tables())
</div>
$(_results_save())
$(_results_multi())
</div>
<div v-else class="text-body1 text-grey-7">Starting the Results tab.</div>
"""

const RESULTS_CSS = """
<style>
.htg-results-settings { width: 20rem; flex-shrink: 0; gap: 4px; }
.htg-results-main { flex: 1 1 0; min-width: 0; }
.htg-results .q-btn-toggle, [data-mark=save-dialog] .q-btn-toggle { box-shadow: 0 1px 3px rgba(0,0,0,.2); }
.htg-w40 { width: 10rem; }
.htg-nowrap { white-space: nowrap; flex-shrink: 0; } .htg-results-settings .col-grow { min-width: 0; flex-basis: 0; }
.htg-species { max-height: 18rem; overflow: auto; width: 100%; }
.htg-shrink { min-width: 0; flex-basis: 0; }
.htg-points { width: 14rem; flex-shrink: 0; max-height: 24rem; border: 1px solid rgba(0,0,0,.12); }
.htg-wrap-heads th { white-space: normal; } .htg-differences { align-self: flex-start; }
.htg-hint { text-decoration: underline dotted; cursor: help; }
.htg-swatch { display: inline-block; width: 22px; height: 0; border-top: 3px solid; flex-shrink: 0; }
.htg-colour { display: inline-block; width: 12px; height: 12px; }
.htg-plot { width: 100%; height: 32rem; } .htg-plot-tall { height: 44rem; } .htg-plot-fill { width: 100%; height: 100%; }
.htg-preview { width: 100%; max-width: $(PREVIEW_PX)px; border: 1px solid rgba(0,0,0,.2); }
</style>"""

"""JavaScript methods of the Results tab (declared in page_js.jl)."""
const RESULTS_JS = """
resultsOp(op, ...args) {
  this.handle_event({op: op, args: args}, 'results_op');
},
resultsFilter(val, update, list) {
  update(() => {
    const n = (val || '').toLowerCase();
    this.results_filtered[list] = n === '' ? null : (this.results_view[list] || []).filter(o => o.label.toLowerCase().indexOf(n) > -1);
  });
},
resultsSpecies() {
  const n = (this.results_species_filter || '').trim().toLowerCase();
  return (this.results_view.species || []).filter(s => s.name.toLowerCase().indexOf(n) > -1);
},
htgDownload(url) {
  const a = document.createElement('a');
  a.href = url; a.download = '';
  document.body.appendChild(a); a.click(); a.remove();
}
"""

@event :results_op begin
    results_enqueue!(__model__, event)
end
