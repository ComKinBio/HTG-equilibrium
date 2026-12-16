# The page's own JavaScript methods and data, for all tabs together: Stipple keeps
# only the last `@methods` and `@client_data` of an app.

const QUEUE_JS = """
queueOp(op, ...args) {
  this.handle_event({op: op, args: args}, 'queue_op');
}
"""

@methods [CASE_JS, QUEUE_JS, RESULTS_JS]

@client_data begin
    case_filtered = Dict{String,Any}()
    caseCheckDismiss = nothing
    results_filtered = Dict{String,Any}()
    results_species_filter = ""
end
