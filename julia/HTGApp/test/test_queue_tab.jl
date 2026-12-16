# The Queue tab without the page (Python: tests/test_compare_tab.py, the queue
# part): texts, the view of a pool, and the actions. The page itself is checked
# by the self-test (test/selftest.jl).
using HTGApp: elapsed_text, working_on_text, worker_rows, saved_place, run_text, queue_view, apply_workers!, cancel_run!,
              worker_limit, workers_caption, queue_tab_html, QUEUE_EMPTY, MAX_LOG_LINES

"""A pool that is never started, so its runs stay as the test sets them."""
idle_pool(model) = (pool = WorkerPool(1; model, warm_up=false, chain_solver=stand_in); pool.started = true; pool)

@testset "Queue tab" begin
    @testset "texts" begin
        status = OrderedDict{String,Any}("queued_pieces" => 0, "target" => 2, "workers" => [
            Dict{String,Any}("id" => 2, "state" => "busy", "message" => "", "case" => "manure", "point" => (400.0, 240.0)),
            Dict{String,Any}("id" => 1, "state" => "warming", "message" => "compiling the equation of state", "case" => "",
                             "point" => nothing),
            Dict{String,Any}("id" => 3, "state" => "crashed", "message" => "boom\nStacktrace: …", "case" => "", "point" => nothing)])
        rows = worker_rows(status)
        @test rows[1] == Dict("id" => 1, "state" => "warming", "case" => "", "working_on" => "compiling the equation of state")
        @test rows[2]["working_on"] == "T = 400 °C, P = 240 bar" && rows[2]["case"] == "manure"
        @test rows[3]["working_on"] == "boom"
        @test working_on_text((400.0, 240.0), "K", "MPa") == "T = 673.15 K, P = 24 MPa"
        @test elapsed_text(nothing, nothing) == "" && elapsed_text(0.0, 45.2) == "45 s" && elapsed_text(0.0, nothing, 119.0) == "119 s"
        @test elapsed_text(1.0, 241.0) == "4.0 min" && elapsed_text(0.0, nothing, 144.0) == "2.4 min"

        dir = realpath(mktempdir())
        folder = mkpath(joinpath(dir, "results", "manure-1"))
        @test saved_place(folder, joinpath(dir, "results")) == joinpath("results", "manure-1")
        @test saved_place(folder, joinpath(dir, "a", "results")) == folder && saved_place(folder) == folder
        r = (done_points=8, total=13, failed_points=0, started=nothing, finished=nothing, finished_running=false, output_dir=nothing)
        @test run_text(r) == "8 of 13 points"
        @test run_text(merge(r, (started=0.0,)); now=144.0) == "8 of 13 points · 2.4 min"
        done = merge(r, (done_points=13, failed_points=1, started=1.0, finished=241.0, finished_running=true, output_dir=folder))
        @test run_text(done, joinpath(dir, "results")) == "13 of 13 points, 1 failed · 4.0 min"   # nothing saved
        write(joinpath(folder, "summary.csv"), "T_C\n")
        @test run_text(done, joinpath(dir, "results")) == "13 of 13 points, 1 failed · 4.0 min · saved in $(joinpath("results", "manure-1"))"
        @test workers_caption(19) == "Number of points solved at the same time (maximum 19). Allowing more workers increases memory usage."
        # one thread is kept for the app
        @test worker_limit(20) == 19 && worker_limit(2) == 1 && worker_limit(1) == 1
    end

    @testset "the view of a pool, and the actions" begin
        work = realpath(mktempdir())
        state = State(; results_dir=joinpath(work, "results"), cases_dir=work, settings=load_settings(mktempdir()))
        v = queue_view(state)
        @test !v["ready"] && isempty(v["workers"]) && isempty(v["runs"]) && v["caption"] == workers_caption(worker_limit())
        @test apply_workers!(state, "2") === nothing && cancel_run!(state, 1) === nothing   # still loading

        model = load_model(; user_data=nothing)
        use_model!(state, model)
        state.settings["pressure_unit"] = "MPa"
        pool = state.pool = idle_pool(model)
        first_run = submit(state, load_case(HTGEquilibrium.CASE_TEMPLATE))
        case = load_case(HTGEquilibrium.CASE_TEMPLATE)
        case.name = "second"
        second = submit(state, case)
        v = queue_view(state)
        @test [c["title"] for c in v["runs"]] == ["#2 second", "#1 $(first_run.name)"]   # newest first
        card = v["runs"][1]
        @test card["status"] == "queued" && card["colour"] == "orange" && card["progress"] == 0 && !card["finished"]
        @test card["text"] == "0 of $(second.total) points" && !card["log_open"] && card["log"] == ""

        # the log is sent only when it is open, and only its last lines
        append!(second.log, ["line $i" for i in 1:MAX_LOG_LINES+10])
        v = queue_view(state, [second.id])
        @test v["runs"][1]["log_open"] && startswith(v["runs"][1]["log"], "line 11\n") && endswith(v["runs"][1]["log"], "line $(MAX_LOG_LINES + 10)")
        @test v["runs"][2]["log"] == ""

        cancel_run!(state, second.id)
        cancel_run!(state, 10^6)   # no such run
        card = queue_view(state)["runs"][1]
        @test second.status == "cancelled" && card["finished"] && card["colour"] == "grey" && first_run.status == "queued"

        # the number of workers: a whole number from 1 to the limit; an empty field changes nothing
        pool.started = false
        @test apply_workers!(state, "") === nothing && apply_workers!(state, "x") === nothing &&
              apply_workers!(state, nothing) === nothing && pool.target == 1
        @test apply_workers!(state, "100000") == worker_limit() == pool.target
        @test apply_workers!(state, "-3") == 1 && apply_workers!(state, 1.2) == 1 && pool.target == 1

        # started: the run is solved and saved, the card says where
        HTGEquilibrium.start(pool)
        @test wait(first_run, 60)
        card = queue_view(state)["runs"][2]
        @test card["status"] == "done" && card["colour"] == "positive" && card["progress"] == 1 && card["finished"]
        @test startswith(card["text"], "$(first_run.total) of $(first_run.total) points, $(first_run.total) failed · ")
        @test endswith(card["text"], " · saved in $(joinpath("results", basename(first_run.output_dir)))")
        shutdown(pool)
    end

    @testset "page markup" begin
        html = queue_tab_html()
        @test occursin(QUEUE_EMPTY, html)
        # the runs first, then the collapsed worker table
        @test findfirst("data-run", html)[1] < findfirst("queue-workers-section", html)[1] < findfirst("<q-table", html)[1]
        for word in ("label=\"Workers\"", "label=\"Apply\"", "label=\"Cancel\"", "label=\"Results\"", "label=\"Log\"", ">Runs<")
            @test occursin(word, html)
        end
    end
end
