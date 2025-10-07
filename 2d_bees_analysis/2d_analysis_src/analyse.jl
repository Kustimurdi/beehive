using Base.Threads
using Distributed

function axis_score(n_values, eps=1e-9)
    n_max = maximum(n_values)
    n_sum = sum(n_values)
    if n_sum == 0
        return 0.0
    end
    n_second_highest = sort(n_values)[end-1]
    frac = n_max/n_sum
    dominance = (n_max - n_second_highest)/(n_max + eps)
    axis_score = frac * dominance
    return axis_score
end

function check_id(states_values)
    n1_max = maximum(states_values.n1)
    n2_max = maximum(states_values.n2)
    #println("n1 max: ", n1_max)
    #println("n2 max: ", n2_max)
    #println("id of n1 max: ", states_values[states_values.n1 .== n1_max, :bee_id][1])
    #println("id of n2 max: ", states_values[states_values.n2 .== n2_max, :bee_id][1])
    return states_values[states_values.n1 .== n1_max, :bee_id] == states_values[states_values.n2 .== n2_max, :bee_id]
end

function analyze_run(states_df; avg_timesteps=5)
    if avg_timesteps < 1
        println("invaled value for avg_timesteps")
        return 1
    end
    considered_timesteps = unique(sort(states_df.time))[end-avg_timesteps+1:end]
    sum_score_n1 = 0
    sum_score_n2 = 0
    id_is_same = false
    for t in considered_timesteps
        t_states = states_df[states_df.time .== t, :]
        sum_score_n1 += axis_score(t_states.n1)
        sum_score_n2 += axis_score(t_states.n2)
        if id_is_same == false
            id_is_same = check_id(t_states)
        end
    end
    avg_score_n1 = sum_score_n1/avg_timesteps
    avg_score_n2 = sum_score_n2/avg_timesteps
    return (score_n1 = avg_score_n1,
            score_n2 = avg_score_n2,
            id_is_same = id_is_same)
end

function analyze_runs(runs; avg_timesteps=5)
    df_list = DataFrame[]
    for run in runs 
        states_df = run.states
        run_result = analyze_run(states_df, avg_timesteps=avg_timesteps)
        cfg = run.config  # cfg is a DataFrame with one row
        cfg = deepcopy(cfg)  # avoid mutating original config
        # Add new columns for results
        cfg[!, :score_n1] .= run_result.score_n1
        cfg[!, :score_n2] .= run_result.score_n2
        cfg[!, :id_is_same] .= run_result.id_is_same
        cfg[!, :run_path] .= run.run_path
        push!(df_list, cfg)
    end
    return vcat(df_list...)
end

# Helper function to analyze a single run (for parallelization)
function analyze_single_run(run; avg_timesteps=5)
    states_df = run.states
    run_result = analyze_run(states_df, avg_timesteps=avg_timesteps)
    cfg = deepcopy(run.config)  # avoid mutating original config
    # Add new columns for results
    cfg[!, :score_n1] .= run_result.score_n1
    cfg[!, :score_n2] .= run_result.score_n2
    cfg[!, :id_is_same] .= run_result.id_is_same
    cfg[!, :run_path] .= run.run_path
    return cfg
end

# Parallel version using threads (shared memory)
function analyze_runs_threaded(runs; avg_timesteps=5)
    n_runs = length(runs)
    results = Vector{DataFrame}(undef, n_runs)
    
    Threads.@threads for i in 1:n_runs
        results[i] = analyze_single_run(runs[i], avg_timesteps=avg_timesteps)
    end
    
    return vcat(results...)
end





# Parallel version using distributed computing (multiple processes)
function analyze_runs_distributed(runs; avg_timesteps=5)
    # Use pmap for automatic load balancing across processes
    results = pmap(run -> analyze_single_run(run, avg_timesteps=avg_timesteps), runs)
    return vcat(results...)
end













function score_dominance(states_df, timestamp)
    t_states = states_df[states_df.time .== timestamp, :]
    if nrow(t_states) == 0
        println("invalid timestamp")
        return 1
    end
    n1_max = maximum(t_states.n1)
    n2_max = maximum(t_states.n2)
    n1_sum = sum(t_states.n1)
    n2_sum = sum(t_states.n2)
    n1_second_highest = sort(t_states.n1)[end-1]
    n2_second_highest = sort(t_states.n2)[end-1]
    eps = pow(10, -9)
    score_n1 = (n1_max/n1_sum) * (n1_max - n1_second_highest)/(n1_max + eps)
    score_n2 = (n2_max/n2_sum) * (n2_max - n2_second_highest)/(n2_max + eps)
    return (score_n1, score_n2)
end

function check_id(states_df, timestamp)
    t_states = states_df[states_df.time .== timestamp, :]
    if nrow(t_states) == 0
        println("invalid timestamp")
        return 1
    end
    n1_max = maximum(t_states.n1)
    n2_max = maximum(t_states.n2)
    n1_max_id = t_states[t_states.n1 .== n1_max, :bee_id]
    n2_max_id = t_states[t_states.n2 .== n2_max, :bee_id]
    return n1_max_id == n2_max_id
end
