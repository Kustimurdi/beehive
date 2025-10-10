# Include interaction kernel functions
include("interaction_kernels.jl")

function get_production_rates(current_suppression_values::Array{Bool, 2}, production_rate::Float64)::Array{Float64, 2}
    # Calculate production rates based on suppression states
    # If q is true, production rate is 0.0, otherwise it's production_rate
    bees_production_rates = map(q -> q ? 0.0 : production_rate, current_suppression_values)
    return bees_production_rates
end

function get_degeneration_rates(current_task_values::Array{Int, 2}, degeneration_rate::Float64)::Array{Float64, 2}
    # Calculate degeneration rates based on current gene counts
    bees_degeneration_rates = map(n -> degeneration_rate * n, current_task_values)
    return bees_degeneration_rates
end

function get_resolve_suppression_rates(current_suppression_values::Array{Bool, 2}, 
                                suppression_starting_times::Array{Float64, 2},
                                resolve_suppression_rate::Float64, 
                                time_period_suppression::Float64,
                                current_time::Float64)::Array{Float64, 2}
    # Calculate suppression resolution rates based on suppression states and time
    return map((q, start_time) -> (q && (current_time - start_time) >= time_period_suppression) ? 
                resolve_suppression_rate : 0.0, current_suppression_values, suppression_starting_times)
end

"""
    interaction_kernel(bee1_task_values, bee2_task_values, target_task, config)

Calculate interaction kernel between two bees for a specific task.

Returns the strength of influence that bee2 has on bee1 for the target task.
"""
function interaction_kernel(bee1_task_values::Vector{Int}, bee2_task_values::Vector{Int}, 
                           target_task::Int, config::nHiveConfig)::Float64
    # Get the calculation functions from the dictionaries
    prefactor_fn = PREFACTOR_FUNCTIONS[config.interaction_kernel_prefactor_type]
    sigmoid_arg_fn = SIGMOID_ARG_FUNCTIONS[config.interaction_kernel_heaviside_arg_type]
    
    # Calculate components
    prefactor = prefactor_fn(bee1_task_values, bee2_task_values, target_task)
    sigmoid_arg = sigmoid_arg_fn(bee1_task_values, bee2_task_values, target_task)
    
    # Apply sigmoid transformation
    sigmoid_factor = 1.0 / (1.0 + exp(-config.lambda_sensitivity * sigmoid_arg))
    
    return prefactor * sigmoid_factor
end

"""
    get_interaction_rates(current_task_values, config)

Calculate individual interaction rates for all bee pairs and tasks.

Returns a 3D array where result[bee_i, bee_j, task_k] represents the interaction rate
from bee_j influencing bee_i on task_k.

Dimensions: (n_bees, n_bees, n_tasks)
- First dimension: target bee (being influenced)
- Second dimension: source bee (providing influence) 
- Third dimension: task being influenced
"""

function get_interaction_rates(current_task_values::Array{Int, 2}, 
                               config::nHiveConfig)::Array{Float64, 3}
    """
    Calculate individual interaction rates for all bee pairs and tasks.
    
    Returns a 3D array where result[bee_i, bee_j, task_k] represents the interaction rate
    from bee_j influencing bee_i on task_k.
    
    Dimensions: (n_bees, n_bees, n_tasks)
    - First dimension: target bee (being influenced)
    - Second dimension: source bee (providing influence) 
    - Third dimension: task being influenced
    """
    n_bees, n_tasks = size(current_task_values)
    interaction_rates = zeros(Float64, n_bees, n_bees, n_tasks)
    
    # For each target bee (being influenced)
    for bee_i in 1:n_bees
        bee_i_tasks = current_task_values[bee_i, :]
        
        # For each source bee (providing influence)
        for bee_j in 1:n_bees
            if bee_j != bee_i  # No self-interaction
                bee_j_tasks = current_task_values[bee_j, :]
                
                # For each task
                for task_k in 1:n_tasks
                    # Calculate interaction kernel (bee_j influences bee_i on task_k)
                    kernel_value = interaction_kernel(bee_i_tasks, bee_j_tasks, task_k, config)
                    
                    # Scale by base interaction rate
                    interaction_rates[bee_i, bee_j, task_k] = config.interaction_rate * kernel_value
                end
            end
            # Note: interaction_rates[bee_i, bee_i, task_k] remains 0.0 (no self-interaction)
        end
    end
    
    return interaction_rates
end

function produce_gene!(current_task_values::Array{Int, 2}, bee_id::Int, task_id::Int)
    # Increment the gene count for the specified bee
    current_task_values[bee_id, task_id] += 1
end

function degenerate_gene!(current_task_values::Array{Int, 2}, bee_id::Int, task_id::Int)
    # Decrement the gene count for the specified bee if it's greater than zero
    if current_task_values[bee_id, task_id] > 0
        current_task_values[bee_id, task_id] -= 1
    end
end

function suppress_gene!(current_suppression_values::Array{Bool, 2},
                        suppression_starting_times::Array{Float64, 2},
                        bee_id::Int, task_id::Int, current_time::Float64)
    # Suppress the gene for the specified bee and record the starting time
    current_suppression_values[bee_id, task_id] = true
    suppression_starting_times[bee_id, task_id] = current_time
end

function resolve_suppression!(current_suppression_values::Array{Bool, 2},
                             suppression_starting_times::Array{Float64, 2},
                             bee_id::Int, task_id::Int)
    # Resolve suppression for the specified bee and task
    current_suppression_values[bee_id, task_id] = false
    suppression_starting_times[bee_id, task_id] = 0.0  # Reset suppression start time
end

"""
    collect_all_rates(hive::nHive)

Collects all possible action rates from the four rate functions and returns them as 
flat vectors with corresponding action metadata.

Returns:
- `rates::Vector{Float64}`: Flat vector of all positive rates
- `actions::Vector{NamedTuple}`: Corresponding action metadata for each rate
  Each action has fields: (:type, :bee1, :bee2, :task)
  - type: :produce, :degenerate, :resolve, or :suppress
  - bee1: primary bee involved (target for produce/degenerate/resolve, suppressor for suppress)
  - bee2: secondary bee (only used for :suppress actions, otherwise same as bee1)
  - task: task ID involved
"""
function collect_all_rates(hive::nHive)
    # Get all rate matrices
    production_rates = get_production_rates(hive.current_suppression_values, hive.config.production_rate)
    degeneration_rates = get_degeneration_rates(hive.current_task_values, hive.config.degeneration_rate)
    resolve_rates = get_resolve_suppression_rates(
        hive.current_suppression_values, hive.suppression_starting_times,
        hive.config.resolve_suppression_rate, hive.config.time_period_suppression, 
        hive.current_time
    )
    interaction_rates = get_interaction_rates(hive.current_task_values, hive.config)
    
    # Initialize output vectors
    rates = Float64[]
    actions = NamedTuple{(:type, :bee1, :bee2, :task), Tuple{Symbol, Int, Int, Int}}[]
    
    # Collect production rates
    for bee in 1:hive.config.n_bees, task in 1:hive.config.n_tasks
        rate = production_rates[bee, task]
        if rate > 0
            push!(rates, rate)
            push!(actions, (type=:produce, bee1=bee, bee2=bee, task=task))
        end
    end
    
    # Collect degeneration rates
    for bee in 1:hive.config.n_bees, task in 1:hive.config.n_tasks
        rate = degeneration_rates[bee, task]
        if rate > 0
            push!(rates, rate)
            push!(actions, (type=:degenerate, bee1=bee, bee2=bee, task=task))
        end
    end
    
    # Collect resolve suppression rates
    for bee in 1:hive.config.n_bees, task in 1:hive.config.n_tasks
        rate = resolve_rates[bee, task]
        if rate > 0
            push!(rates, rate)
            push!(actions, (type=:resolve, bee1=bee, bee2=bee, task=task))
        end
    end
    
    # Collect interaction (suppression) rates
    for bee1 in 1:hive.config.n_bees, bee2 in 1:hive.config.n_bees, task in 1:hive.config.n_tasks
        if bee1 != bee2  # No self-interaction
            rate = interaction_rates[bee1, bee2, task]
            if rate > 0
                push!(rates, rate)
                push!(actions, (type=:suppress, bee1=bee1, bee2=bee2, task=task))
            end
        end
    end
    
    return rates, actions
end

"""
    execute_action!(hive::nHive, action)

Executes a single action on the hive state and updates event counters.

# Arguments
- `hive::nHive`: The hive state to modify
- `action::NamedTuple`: Action with fields (:type, :bee1, :bee2, :task)

The function executes the appropriate state change and increments the corresponding
event counter for tracking simulation statistics.
"""
function execute_action!(hive::nHive, action)
    type, bee1, bee2, task = action.type, action.bee1, action.bee2, action.task
    
    if type == :produce
        # Produce a gene for bee1, task
        produce_gene!(hive.current_task_values, bee1, task)
        hive.current_epoch_production_count[bee1, task] += 1
        
    elseif type == :degenerate
        # Degenerate a gene for bee1, task
        degenerate_gene!(hive.current_task_values, bee1, task)
        hive.current_epoch_degeneration_count[bee1, task] += 1
        
    elseif type == :resolve
        # Resolve suppression for bee1, task
        resolve_suppression!(hive.current_suppression_values, hive.suppression_starting_times, bee1, task)
        hive.current_epoch_resolution_count[bee1, task] += 1
        
    elseif type == :suppress
        # bee1 suppresses bee2's task
        suppress_gene!(hive.current_suppression_values, hive.suppression_starting_times, bee2, task, hive.current_time)
        hive.current_epoch_suppression_count[bee2, task] += 1
        
    else
        error("Unknown action type: $type")
    end
end

"""
    select_gillespie_action(rates::Vector{Float64}, actions::Vector)

Performs Gillespie selection: randomly chooses an action based on rates.

# Arguments
- `rates::Vector{Float64}`: Vector of positive rates for each possible action
- `actions::Vector`: Corresponding actions for each rate

# Returns
- `selected_action`: The chosen action
- `total_rate::Float64`: Sum of all rates (needed for time step calculation)

Returns `nothing, 0.0` if no actions are available (total_rate == 0).

This implements the standard Gillespie algorithm selection step:
1. Sum all rates to get total_rate
2. Draw random number r from [0, total_rate)
3. Find which "bin" r falls into by cumulative summation
"""
function select_gillespie_action(rates::Vector{Float64}, actions::Vector)
    # Check if any actions are available
    total_rate = sum(rates)
    if total_rate == 0.0 || length(rates) == 0
        return nothing, 0.0
    end
    
    # Draw random number from [0, total_rate)
    r = rand() * total_rate
    
    # Find which bin the random number falls into
    cumulative_rate = 0.0
    for (i, rate) in enumerate(rates)
        cumulative_rate += rate
        if r <= cumulative_rate
            return actions[i], total_rate
        end
    end
    
    # Fallback (should never reach here due to floating point precision)
    # If we somehow don't find a bin, return the last action
    return actions[end], total_rate
end

"""
    advance_gillespie_time!(hive::nHive, total_rate::Float64)

Advances simulation time according to Gillespie algorithm.

# Arguments
- `hive::nHive`: Hive object whose current_time will be updated
- `total_rate::Float64`: Sum of all action rates

In the Gillespie algorithm, the time between events follows an exponential 
distribution with rate parameter equal to the total rate. The time step is:
    dt = -ln(r) / total_rate
where r is a random number from (0,1].

Returns the time step taken.
"""
function advance_gillespie_time!(hive::nHive, total_rate::Float64)
    if total_rate <= 0.0
        # No events possible, time doesn't advance
        return 0.0
    end
    
    # Draw from exponential distribution
    # Note: rand() gives [0,1), but we need (0,1] for log, so use 1-rand()
    # or equivalently, just use rand() since log(rand()) works fine in practice
    dt = -log(rand()) / total_rate
    
    # Advance the hive time
    hive.current_time += dt
    
    return dt
end

"""
    gillespie_step!(hive::nHive)

Performs one step of the Gillespie algorithm for the multi-task hive simulation.

# Arguments
- `hive::nHive`: The hive state to advance

# Returns
- `true` if an event occurred and time advanced
- `false` if no events are possible (simulation should terminate)

This function:
1. Collects all possible action rates using collect_all_rates()
2. Selects a random action using select_gillespie_action()
3. Executes the selected action using execute_action!()
4. Advances time using advance_gillespie_time!()

If no actions are possible (total rate = 0), returns false to indicate 
the simulation has reached a steady state.
"""
function gillespie_step!(hive::nHive)
    # Step 1: Collect all possible actions and their rates
    rates, actions = collect_all_rates(hive)
    
    # Step 2: Select which action to perform (returns nothing if no actions available)
    selected_action, total_rate = select_gillespie_action(rates, actions)
    
    # Check if any actions are possible
    if selected_action === nothing
        return false  # No events possible, simulation terminates
    end
    
    # Step 3: Execute the selected action
    execute_action!(hive, selected_action)
    
    # Step 4: Advance time
    advance_gillespie_time!(hive, total_rate)
    
    return true  # Event occurred successfully
end

function document_history!(results::nSimulationResults, hive::nHive)
    # Record the current state and event counts in the history matrices
    time_index = floor(Int, hive.current_time / hive.config.record_history_interval) + 1
    
    # Make sure we don't exceed the allocated history size
    max_index = size(results.bees_tasks_history, 3)
    if time_index <= max_index
        # Record current bee states for all tasks
        results.bees_tasks_history[:, :, time_index] = hive.current_task_values
        results.bees_suppression_history[:, :, time_index] = hive.current_suppression_values
        
        # Record event counts for this epoch for all tasks
        results.production_count_history[:, :, time_index] = hive.current_epoch_production_count
        results.degeneration_count_history[:, :, time_index] = hive.current_epoch_degeneration_count
        results.suppression_count_history[:, :, time_index] = hive.current_epoch_suppression_count
        results.resolution_count_history[:, :, time_index] = hive.current_epoch_resolution_count
        
        # Reset epoch counters for next epoch
        fill!(hive.current_epoch_production_count, 0)
        fill!(hive.current_epoch_degeneration_count, 0)
        fill!(hive.current_epoch_suppression_count, 0)
        fill!(hive.current_epoch_resolution_count, 0)
    end
end

"""
    run_gillespie_simulation!(hive::nHive, results::nSimulationResults)

Runs the full Gillespie simulation loop, updating the hive state and recording history.

# Arguments
- `hive::nHive`: The hive state to simulate
- `results::nSimulationResults`: Results object to record history and statistics

Simulation proceeds until:
- `hive.current_time` >= `hive.config.max_simulation_time`
- No more events are possible (gillespie_step! returns false)

History is recorded at intervals specified by `hive.config.record_history_interval`.
At the end, updates results metadata including final_time, total_events, and config.
"""
function run_gillespie_simulation!(hive::nHive; verbose::Bool=false)
    # Record initial state at time 0
    results = nSimulationResults(hive.config)  # Reset results to ensure clean state
    document_history!(results, hive)
    
    next_record_time = hive.config.record_history_interval
    total_events = 0
    
    while hive.current_time < hive.config.max_simulation_time
        # Run one Gillespie step
        event_occurred = gillespie_step!(hive)
        if !event_occurred
            break  # No more events possible
        end
        
        total_events += 1
        
        # Record history if we've reached the next interval
        if hive.current_time >= next_record_time
            document_history!(results, hive)
            next_record_time += hive.config.record_history_interval
        end

        if verbose && total_events % 1000 == 0
            println("Time: $(round(hive.current_time, digits=2)), Events: $total_events")
        end
    end
    
    # Store final metadata in results
    results.final_time = hive.current_time
    results.total_events = total_events
    results.config = hive.config
    
    # Update total event counters - sum over all bees and time periods for each task
    results.total_production_events = vec(sum(results.production_count_history, dims=(1,3)))
    results.total_degeneration_events = vec(sum(results.degeneration_count_history, dims=(1,3)))
    results.total_suppression_events = vec(sum(results.suppression_count_history, dims=(1,3)))
    results.total_resolution_events = vec(sum(results.resolution_count_history, dims=(1,3)))

    return results
end



