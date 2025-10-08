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