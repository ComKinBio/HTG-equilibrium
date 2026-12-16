# The Queue tab (Python: gui/queue_tab.py, gui/common.py elapsed): the worker
# pool and the progress of the runs.
#
# Everything comes from the pool, so a reloaded page shows the same. The page
# shows three fields of the model:
#
#   queue_view     queue_view(state, open logs): worker rows and run cards
#   queue_workers  the text of the Workers field (set by the server when the
#                  pool starts and after Apply; typing changes it in the page only)
#   queue_open     the runs (ids) whose log is open in this page; only their
#                  logs are sent
#
# A task of the page (`queue_start!`) sends the view every second if it changed;
# every action (`queue_op`) sends it at once. Both run on the computing threads,
# not on the thread that serves the page: while the solver's warm-up compiles,
# code that still has to be compiled waits for it, and the page with it.

workers_caption(limit) = "Number of points solved at the same time (maximum $limit). Allowing more workers increases memory usage."
const QUEUE_EMPTY = "No runs yet. Add a case to the queue from the Case tab."
const WORKER_COLUMNS = (("id", "Worker"), ("state", "State"), ("case", "Case"), ("working_on", "Working on"))
const STATUS_COLOURS = Dict("done" => "positive", "cancelled" => "grey", "running" => "primary")
"""Lines of a run's log that are shown (the last ones; Python: ui.log(max_lines=500))."""
const MAX_LOG_LINES = 500

"""
The most workers the app uses: one thread fewer than Julia has for computing (at
least 1). A solve keeps its thread until the point is done, so with every thread
solving, the Case tab would not answer.
"""
worker_limit(threads=Threads.nthreads(:default)) = max(1, threads - 1)

"""How long a run has taken: "45 s", "2.4 min", "" before it starts."""
function elapsed_text(started, finished, now=time())
    started === nothing && return ""
    seconds = something(finished, now) - started
    return seconds >= 120 ? @sprintf("%.1f min", seconds / 60) : @sprintf("%.0f s", seconds)
end

"""'T = 400 °C, P = 240 bar' in the display units (Python: point_text)."""
function working_on_text((T, P), t_unit="C", p_unit="bar")
    return "T = $(Units.display(T, t_unit)) $(Units.label(t_unit)), P = $(Units.display(P, p_unit)) $(Units.label(p_unit))"
end

"""Rows of the worker table: Worker · State · Case · Working on."""
function worker_rows(status, t_unit="C", p_unit="bar")
    return [begin
                point = get(worker, "point", nothing)
                message = first(split(get(worker, "message", ""), '\n'))   # a crash message has a stack trace
                Dict{String,Any}("id" => worker["id"], "state" => worker["state"], "case" => get(worker, "case", ""),
                                 "working_on" => point === nothing ? String(message) : working_on_text(point, t_unit, p_unit))
            end
            for worker in sort(status["workers"]; by=w -> w["id"])]
end

"""'results/manure-20260102-030405' (relative to the folder above the results folder)."""
function saved_place(output_dir, results_dir=nothing)
    results_dir === nothing && return String(output_dir)
    rel = relpath(output_dir, dirname(results_dir))
    return isabspath(rel) || first(splitpath(rel)) == ".." ? String(output_dir) : rel
end

"""'8 of 13 points · 2.4 min' or '13 of 13 points, 1 failed · 4.0 min · saved in results/…'."""
function run_text(r, results_dir=nothing; now=time())
    text = "$(r.done_points) of $(r.total) points"
    r.failed_points > 0 && (text *= ", $(r.failed_points) failed")
    r.started === nothing || (text *= " · $(elapsed_text(r.started, r.finished, now))")
    if r.finished_running && r.output_dir !== nothing && isfile(joinpath(r.output_dir, "summary.csv"))
        text *= " · saved in $(saved_place(r.output_dir, results_dir))"
    end
    return text
end

"""What the card of run `r` shows; the log only when it is open."""
function run_card(r, results_dir=nothing; log_open=false)
    return Dict{String,Any}(
        "id" => r.id, "title" => "#$(r.id) $(r.name)", "status" => r.status,
        "colour" => get(STATUS_COLOURS, r.status, "orange"),
        "progress" => r.total > 0 ? r.done_points / r.total : 1.0,
        "text" => run_text(r, results_dir), "finished" => r.finished_running, "log_open" => log_open,
        "log" => log_open ? join(last(r.log, MAX_LOG_LINES), "\n") : "")
end

"""Everything the Queue tab shows: the workers and the runs, newest first."""
function queue_view(state::State, open_logs=Int[])
    pool = state.pool
    limit = worker_limit()
    view = Dict{String,Any}("ready" => pool !== nothing, "limit" => limit, "caption" => workers_caption(limit),
                            "workers" => Any[], "runs" => Any[])
    pool === nothing && return view
    view["workers"] = worker_rows(status(pool), state.settings["temperature_unit"], state.settings["pressure_unit"])
    # under the pool's lock: the workers change the runs and their logs
    view["runs"] = lock(pool.lock) do
        [run_card(r, state.results_dir; log_open=r.id in open_logs) for r in reverse(pool.runs)]
    end
    return view
end

"""
Use the number of workers typed in the field (Python: _apply): a whole number
from 1 to the limit. Returns it, or `nothing` for an empty or unreadable field.
"""
function apply_workers!(state::State, text)
    state.pool === nothing && return nothing
    value = text isa Real ? Float64(text) : tryparse(Float64, strip(string(something(text, ""))))
    (value === nothing || !isfinite(value)) && return nothing
    n = round(Int, clamp(value, 1, worker_limit()))
    set_workers(state.pool, n)
    return n
end

"""Cancel the run with this id (no error if it is gone or finished)."""
function cancel_run!(state::State, id)
    state.pool === nothing && return nothing
    i = findfirst(r -> r.id == id, state.pool.runs)
    i === nothing || cancel(state.pool, state.pool.runs[i])
    return nothing
end

# ---------------------------------------------------------------- the page
const QUEUE_PUSH_LOCK = ReentrantLock()

"""Send the view if it changed, and the number of workers once the pool is there."""
function push_queue!(model)
    STATE[] === nothing && return nothing
    lock(QUEUE_PUSH_LOCK) do
        view = queue_view(STATE[], model.queue_open[])
        if view["ready"] && !get(model.queue_view[], "ready", false)
            model.queue_workers[] = string(STATE[].pool.target)
        end
        view == model.queue_view[] || (model.queue_view[] = view)
    end
    return nothing
end

"""Send the view every second while the page is connected (Python: ui.timer(1.0, ...))."""
function queue_start!(model)
    errormonitor(Threads.@spawn :default while model.isready[] && Stipple.isconnected(model) !== false
        push_queue!(model)
        sleep(STATUS_PERIOD)
    end)
    return nothing
end

"""One event of the Queue tab: {op, args}."""
function queue_event!(model, event)
    op = string(get(event, "op", ""))
    args = Any[get(event, "args", Any[])...]
    if op == "apply"
        n = apply_workers!(STATE[], args[1])
        if n !== nothing
            model.queue_workers[] = string(n)
            notify(model, "Using $(plural(n, "worker"))")
        end
    elseif op == "cancel"
        cancel_run!(STATE[], Int(args[1]))
    elseif op == "log"
        id = Int(args[1])
        others = filter(!=(id), model.queue_open[])
        model.queue_open[] = args[2] === true ? [others; id] : others
    elseif op == "results"
        model.tab[] = "results"   # the Results tab will select the run (not ported yet)
    else
        @warn "Unknown Queue tab event" op
    end
    push_queue!(model)
    return nothing
end

"""The Queue tab (the panel's content): the runs, then the worker table, collapsed at first."""
function queue_tab_html()
    columns = [Dict("name" => k, "label" => label, "field" => k, "align" => "left") for (k, label) in WORKER_COLUMNS]
    return """
<div class="column htg-gap16 htg-full" data-mark="queue-tab">
  <div class="row items-end no-wrap htg-gap16 htg-full">
    <q-input :model-value="queue_workers" @update:model-value="v => queue_workers = v" @keyup.enter="queueOp('apply', queue_workers)"
       type="number" min="1" :max="queue_view.limit" step="1" label="Workers" class="htg-w32" :disable="!queue_view.ready"
       data-key="queue.workers"></q-input>
    <q-btn color="primary" outline no-caps label="Apply" :disable="!queue_view.ready" @click="queueOp('apply', queue_workers)"
       data-mark="queue-apply"></q-btn>
    <div class="text-caption text-grey-7 col" data-mark="queue-caption">{{ queue_view.caption }}</div>
  </div>
  <div class="text-h6">Runs</div>
  <div v-if="!(queue_view.runs || []).length" class="text-grey-7" data-mark="queue-empty">$(_attr(QUEUE_EMPTY))</div>
  <q-card v-for="r in queue_view.runs" :key="r.id" class="htg-card htg-full" :data-run="r.id">
    <div class="row items-center htg-gap16 htg-full">
      <div class="text-subtitle1 text-weight-medium" data-mark="run-title">{{ r.title }}</div>
      <q-badge :color="r.colour" data-mark="run-status">{{ r.status }}</q-badge>
      <q-space></q-space>
      <q-btn v-if="!r.finished" flat dense no-caps color="negative" icon="stop" label="Cancel" @click="queueOp('cancel', r.id)"
         data-mark="run-cancel"></q-btn>
      <q-btn flat dense no-caps color="primary" icon="insights" label="Results" @click="queueOp('results', r.id)"
         data-mark="run-results"></q-btn>
    </div>
    <q-linear-progress :value="r.progress" size="10px" data-mark="run-progress"></q-linear-progress>
    <div class="text-caption" data-mark="run-text">{{ r.text }}</div>
    <q-expansion-item label="Log" class="htg-full" :model-value="r.log_open" @update:model-value="v => queueOp('log', r.id, v)"
       data-mark="run-log">
      <div class="htg-log"><div>{{ r.log }}</div></div>
    </q-expansion-item>
  </q-card>
  <q-expansion-item label="Workers" class="htg-full" data-mark="queue-workers-section">
    <q-table :rows="queue_view.workers || []" :columns="$(_attr(JSON.json(columns)))" row-key="id" dense flat bordered hide-pagination
       :pagination="{rowsPerPage: 0}" class="htg-full" data-mark="queue-workers"></q-table>
  </q-expansion-item>
</div>
"""
end

# The log is a reversed column: it stays at its last line while lines are added,
# unless the user has scrolled up.
const QUEUE_CSS = """
<style>
.htg-log { height: 10rem; width: 100%; overflow-y: auto; display: flex; flex-direction: column-reverse; padding: 8px;
  border: 1px solid rgba(0,0,0,.12); border-radius: 4px; font-family: monospace; font-size: 0.8rem; white-space: pre-wrap; }
.htg-log > div { margin-bottom: auto; }
</style>"""

@event :queue_op begin
    model = __model__
    errormonitor(Threads.@spawn :default lock(() -> queue_event!(model, event), QUEUE_PUSH_LOCK))
end
