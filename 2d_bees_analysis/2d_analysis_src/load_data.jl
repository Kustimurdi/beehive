using Pkg
Pkg.activate("/scratch/n/N.Pfaffenzeller/nikolas_nethive/nethive_queen_gene_vector/2d_bees_analysis/env_2d_bees_analysis")
using CSV
using DataFrames
using JSON3

function load_config(config_path::String)
    # Placeholder for loading configuration data
    config = JSON3.read(config_path)
    row = Dict(Symbol(k) => v for (k, v) in pairs(config))

    if haskey(row, :init_n1_range)
        row[:init_n1_min] = row[:init_n1_range][1]
        row[:init_n1_max] = row[:init_n1_range][2]
        delete!(row, :init_n1_range)
    end
    if haskey(row, :init_n2_range)
        row[:init_n2_min] = row[:init_n2_range][1]
        row[:init_n2_max] = row[:init_n2_range][2]
        delete!(row, :init_n2_range)
    end 

    cfg_df = DataFrame([row])
    return cfg_df
end

function load_states(states_path::String)
    # Placeholder for loading states data
    states = CSV.read(states_path, DataFrame)
    return states
end

function load_events(events_path::String)
    # Placeholder for loading events data
    events = CSV.read(events_path, DataFrame)
    return events
end

function load_timeseries(timeseries_path::String)
    # Placeholder for loading timeseries data
    timeseries = CSV.read(timeseries_path, DataFrame)
    return timeseries
end

function load_summary(summary_path::String)
    # Placeholder for loading summary data
    summary = CSV.read(summary_path, DataFrame)
    return summary
end

function load_run(run_path::String)
    # Load all components of a simulation run
    cfg = load_config(joinpath(run_path, "config.json"))
    states = load_states(joinpath(run_path, "states.csv"))
    events = load_events(joinpath(run_path, "events.csv"))
    timeseries = load_timeseries(joinpath(run_path, "timeseries.csv"))
    summary = load_summary(joinpath(run_path, "summary.csv"))
    
    return (run_path=run_path, config=cfg, states=states, events=events, timeseries=timeseries, summary=summary)
end

function build_master_dataframe(base_dir::String)
    rows = DataFrame[]
    
    for entry in readdir(base_dir; join=true)
        config_file = joinpath(entry, "config.json")
        if isfile(config_file)
            println("try loading config file for $(config_file)")
            cfg = load_config(config_file)
            cfg[!, :run_path] .= entry
            push!(rows, cfg)
        end
    end
    master_df = vcat(rows...)
    return master_df
end

function load_runs(runs_paths::Vector{String})
    # Load multiple simulation runs
    runs = [load_run(run_path) for run_path in runs_paths]
    return runs
end





#probably not needed - but could be useful for loading specific components, ich kann ja auch einfach die funktionen aufrufen
function load_run_component(run_path::String, component::Symbol)
    # Load a specific component of a simulation run
    if component == :config
        return load_config(joinpath(run_path, "config.json"))
    elseif component == :states
        return load_states(joinpath(run_path, "states.csv"))
    elseif component == :events
        return load_events(joinpath(run_path, "events.csv"))
    elseif component == :timeseries
        return load_timeseries(joinpath(run_path, "timeseries.csv"))
    elseif component == :summary
        return load_summary(joinpath(run_path, "summary.csv"))
    else
        error("Unknown component: $component")
    end
end