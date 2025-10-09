"""
    save_states_csv(results::nSimulationResults, output_dir::String)

Save the evolution of task values over time to CSV. This is the most essential data.

Creates a CSV with fixed filename: states.csv
Columns: time_step, time, bee_id, task_id, task_value
"""
function save_states_csv(results::nSimulationResults, output_dir::String)
    if !isdir(output_dir)
        mkpath(output_dir)
    end
    
    # Prepare data - pure simulation data only
    n_bees, n_tasks, n_time_points = size(results.bees_tasks_history)
    data = []
    
    for t in 1:n_time_points
        time_value = (t - 1) * results.config.record_history_interval  # Convert index to actual time
        for bee in 1:n_bees
            for task in 1:n_tasks
                task_value = results.bees_tasks_history[bee, task, t]
                if task_value >= 0  # Only record non-negative values (initialized data)
                    push!(data, (time_step=t-1, time=time_value, bee_id=bee, task_id=task, task_value=task_value))
                end
            end
        end
    end
    
    # Convert to DataFrame and save with fixed filename
    df = DataFrame(data)
    
    filepath = joinpath(output_dir, "states.csv")
    CSV.write(filepath, df)
    
    println("Task evolution saved to: $filepath")
    return df
end

"""
    save_simulation_summary_csv(results::nSimulationResults, output_dir::String)

Save simulation results summary to CSV.

Creates a CSV with fixed filename: summary.csv containing only simulation results.
All configuration parameters are saved separately in config.json.
"""
function save_simulation_summary_csv(results::nSimulationResults, output_dir::String)
    if !isdir(output_dir)
        mkpath(output_dir)
    end
    
    # Create summary data - only simulation results
    summary_data = [
        ("parameter", "value"),
        # Results summary only
        ("final_time", results.final_time),
        ("total_events", results.total_events),
        ("total_production_events", sum(results.total_production_events)),
        ("total_degeneration_events", sum(results.total_degeneration_events)),
        ("total_suppression_events", sum(results.total_suppression_events)),
        ("total_resolution_events", sum(results.total_resolution_events))
    ]
    
    df = DataFrame(parameter=String[], value=Any[])
    for (param, val) in summary_data
        push!(df, (parameter=param, value=val))
    end
    
    filepath = joinpath(output_dir, "summary.csv")
    CSV.write(filepath, df)
    
    println("Summary saved to: $filepath")
    return df
end

"""
    save_simulation_results(results::nSimulationResults, output_dir::String;
                           save_states::Bool=true, save_summary::Bool=true, 
                           save_events::Bool=false, save_suppression::Bool=false)

Main function to save simulation results with clean separation approach.

Uses fixed filenames: states.csv, summary.csv, events.csv, suppression.csv

# Arguments
- `results::nSimulationResults`: Results to save
- `output_dir::String`: Output directory (should be the unique folder for this run)
- `save_states::Bool`: Save task value evolution over time (default: true)
- `save_summary::Bool`: Save simulation results summary (default: true)  
- `save_events::Bool`: Save detailed event counts over time (default: false)
- `save_suppression::Bool`: Save suppression states over time (default: false)

# Returns
- `Vector{String}`: List of saved file names
"""
function save_simulation_results(results::nSimulationResults, output_dir::String;
                                save_states::Bool=true,
                                save_summary::Bool=true, save_events::Bool=false,
                                save_suppression::Bool=false)
    
    println("Saving simulation results with clean separation...")
    saved_files = String[]
    
    # Save simulation data to CSV files (pure data, no metadata)
    if save_states
        save_states_csv(results, output_dir)
        push!(saved_files, "states.csv")
    end
    
    if save_summary
        save_simulation_summary_csv(results, output_dir)
        push!(saved_files, "summary.csv")
    end
    
    # Optional detailed data
    if save_events
        save_events_csv(results, output_dir)
        push!(saved_files, "events.csv")
    end
    
    if save_suppression
        save_suppression_csv(results, output_dir)
        push!(saved_files, "suppression.csv")
    end
    
    return saved_files
end

"""
    save_events_csv(results::nSimulationResults, output_dir::String)

Save detailed event counts over time (optional data).

Creates a CSV with fixed filename: events.csv
"""
function save_events_csv(results::nSimulationResults, output_dir::String)
    if !isdir(output_dir)
        mkpath(output_dir)
    end
    
    n_bees, n_tasks, n_time_points = size(results.production_count_history)
    data = []
    
    for t in 1:n_time_points
        time_value = (t - 1) * results.config.record_history_interval
        for bee in 1:n_bees
            for task in 1:n_tasks
                push!(data, (
                    time_step=t-1, 
                    time=time_value, 
                    bee_id=bee, 
                    task_id=task,
                    production_count=results.production_count_history[bee, task, t],
                    degeneration_count=results.degeneration_count_history[bee, task, t],
                    suppression_count=results.suppression_count_history[bee, task, t],
                    resolution_count=results.resolution_count_history[bee, task, t]
                ))
            end
        end
    end
    
    df = DataFrame(data)
    
    filepath = joinpath(output_dir, "events.csv")
    CSV.write(filepath, df)
    
    println("Event counts saved to: $filepath")
    return df
end

"""
    save_suppression_csv(results::nSimulationResults, output_dir::String)

Save suppression states over time (optional data).

Creates a CSV with fixed filename: suppression.csv
"""
function save_suppression_csv(results::nSimulationResults, output_dir::String)
    if !isdir(output_dir)
        mkpath(output_dir)
    end
    
    n_bees, n_tasks, n_time_points = size(results.bees_suppression_history)
    data = []
    
    for t in 1:n_time_points
        time_value = (t - 1) * results.config.record_history_interval
        for bee in 1:n_bees
            for task in 1:n_tasks
                push!(data, (
                    time_step=t-1, 
                    time=time_value, 
                    bee_id=bee, 
                    task_id=task,
                    is_suppressed=results.bees_suppression_history[bee, task, t]
                ))
            end
        end
    end
    
    df = DataFrame(data)
    
    filepath = joinpath(output_dir, "suppression.csv")
    CSV.write(filepath, df)
    
    println("Suppression states saved to: $filepath")
    return df
end

function save_metadata_to_config(config::Dict, output_dir::String)
    if !isdir(output_dir)
        mkpath(output_dir)
    end
    
    # Extract seed from config (it should already be there)
    seed = get(config, "seed", nothing)
    if seed === nothing
        error("Config dictionary must contain a 'seed' entry")
    end
    
    # Create complete config and metadata dictionary
    # Start with a copy of the original config
    metadata = copy(config)
    
    # Add/update run metadata
    metadata["random_seed"] = seed  # Ensure consistent naming
    
    filepath = joinpath(output_dir, "config.json")
    open(filepath, "w") do io
        JSON3.pretty(io, metadata)  # Use JSON3.pretty for consistency
    end
    
    println("Metadata and configuration saved to: $filepath")
    return metadata
end
