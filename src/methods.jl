# Packages are loaded in the main script - no need to load them here

function get_production_rates(current_bees_q::Vector{Bool}, production_rate::Float64)::Vector{Float64}
    # Calculate production rates based on suppression states
    # If q is true, production rate is 0.0, otherwise it's production_rate
    bees_production_rates = map(q -> q ? 0.0 : production_rate, current_bees_q)
    return bees_production_rates
end

function get_degeneration_rates(current_bees_n::Vector{Int}, degeneration_rate::Float64)::Vector{Float64}
    # Calculate degeneration rates based on current gene counts
    bees_degeneration_rates = map(n -> degeneration_rate * n, current_bees_n)
    return bees_degeneration_rates
end

function get_resolve_suppression_rates(current_bees_q::Vector{Bool}, 
                                bees_suppression_starting_time::Vector{Float64}, 
                                config::HiveConfig, current_time::Float64)::Vector{Float64}
    # Calculate suppression rates based on suppression states and time
    return map((q, start_time) -> (q && (current_time - start_time) >= config.time_period_suppression) ? 
                config.resolve_suppression_rate : 0.0, current_bees_q, bees_suppression_starting_time)
end

function interaction_kernel_gene1(n1_bee1::Int, n2_bee1::Int, n1_bee2::Int, n2_bee2::Int, 
                                 config::HiveConfig; prefactor_type::Symbol=:standard_prefactor, 
                                 heaviside_arg_type::Symbol=:standard_heaviside_arg)::Float64
    prefactor = 0
    heaviside_arg = 0
    if prefactor_type == :standard_prefactor
        prefactor = n1_bee1 * n1_bee2
        #println("prefactor: standard, result: $(prefactor), gene1")
    elseif prefactor_type == :vector_product
        prefactor = n1_bee1 * n1_bee2 + n2_bee1 * n2_bee2
    elseif prefactor_type == :ratios_product
        prefactor = (n1_bee1/(n1_bee1 + n2_bee1 + 1e-9)) * (n1_bee2/(n1_bee2 + n2_bee2 + 1e-9))
        #println("prefactor: ratios_product, result: $(prefactor), gene1")
    else
        throw("$prefactor_type is not a valid argument")
    end

    if heaviside_arg_type == :standard_heaviside_arg
        heaviside_arg = n1_bee2 - n1_bee1
    elseif heaviside_arg_type == :adding_second_gene
        heaviside_arg = n1_bee2 - n1_bee1 + n2_bee1
    elseif heaviside_arg_type == :subtracting_ratios
        heaviside_arg = (n1_bee2/(n1_bee2 + n2_bee2 + 1e-9)) - (n1_bee1/(n1_bee1 + n2_bee1 + 1e-9))
    else
        throw("$heaviside_arg_type is not a valid argument")
    end

    sigmoid_factor = 1.0 / (1.0 + exp(-config.lambda_sensitivity * (heaviside_arg)))
#    println("heaviside arg: $(heaviside_arg)")
#    println("sigmoid factor: $(sigmoid_factor)")
#    println("full interaction rate: ", prefactor*sigmoid_factor)
    return prefactor * sigmoid_factor
end

function interaction_kernel_gene2(n1_bee1::Int, n2_bee1::Int, n1_bee2::Int, n2_bee2::Int, 
                                 config::HiveConfig; prefactor_type::Symbol=:standard_prefactor, 
                                 heaviside_arg_type::Symbol=:standard_heaviside_arg)::Float64
    prefactor = 0
    heaviside_arg = n2_bee2 - n2_bee1 + n1_bee1
    heaviside_arg = 0
    if prefactor_type == :standard_prefactor
        prefactor = n2_bee1 * n2_bee2
        #println("prefactor: standard, result: $(prefactor)")
    elseif prefactor_type == :vector_product
        prefactor = n1_bee1 * n1_bee2 + n2_bee1 * n2_bee2
    elseif prefactor_type == :ratios_product
        prefactor = (n2_bee1/(n1_bee1 + n2_bee1 + 1e-9)) * (n2_bee2/(n1_bee2 + n2_bee2 + 1e-9))
        #println("prefactor: ratios_product, result: $(prefactor)")
    else
        throw("$prefactor_type is not a valid argument")
    end

    if heaviside_arg_type == :standard_heaviside_arg
        heaviside_arg = n2_bee2 - n2_bee1
    elseif heaviside_arg_type == :adding_second_gene
        heaviside_arg = n2_bee2 - n2_bee1 + n1_bee1
    elseif heaviside_arg_type == :subtracting_ratios
        heaviside_arg = (n2_bee2/(n1_bee2 + n2_bee2 + 1e-9)) - (n2_bee1/(n1_bee1 + n2_bee1 + 1e-9))
    else
        throw("$heaviside_arg_type is not a valid argument")
    end

    sigmoid_factor = 1.0 / (1.0 + exp(-config.lambda_sensitivity * (heaviside_arg)))
#    println("heaviside arg: $(heaviside_arg)")
#    println("sigmoid factor: $(sigmoid_factor)")
#    println("full interaction rate: ", prefactor*sigmoid_factor)
    return prefactor * sigmoid_factor
end

function get_interaction_rates(current_bees_n1::Vector{Int}, 
                                 current_bees_n2::Vector{Int},
                                 config::HiveConfig)::Tuple{Vector{Float64}, Vector{Float64}}

    # ATTENTION: HERE I CHANGE THE CONFIGURATION OF THE TERMS USED FOR THE INTERACTION RATES

    # Calculate interaction rates for gene1 and gene2 between all ordered bee pairs
    n_bees = config.n_bees
    n_pairs = n_bees * (n_bees - 1)  # Number of ordered pairs (excluding self-interactions)
    
    interaction_rates_n1 = Vector{Float64}(undef, n_pairs)
    interaction_rates_n2 = Vector{Float64}(undef, n_pairs)
    
    pair_idx = 1
    @inbounds for i in 1:n_bees
        n1_i, n2_i = current_bees_n1[i], current_bees_n2[i]
        for j in 1:n_bees
            if i != j  # Exclude self-interactions
                n1_j, n2_j = current_bees_n1[j], current_bees_n2[j]
                
                # Call the separate kernel functions for flexibility
                interaction_rates_n1[pair_idx] = interaction_kernel_gene1(n1_i, n2_i, n1_j, n2_j, config, prefactor_type=used_prefactor_type, heaviside_arg_type=used_heaviside_arg_type)
                interaction_rates_n2[pair_idx] = interaction_kernel_gene2(n1_i, n2_i, n1_j, n2_j, config, prefactor_type=used_prefactor_type, heaviside_arg_type=used_heaviside_arg_type)
                
                pair_idx += 1
            end
        end
    end
    
    # Scale by interaction rate
    #println("interaction rates before multiplying with alpha: $(interaction_rates_n1) & $(interaction_rates_n2)")
    interaction_rates_n1 .*= config.interaction_rate
    interaction_rates_n2 .*= config.interaction_rate

    return (interaction_rates_n1, interaction_rates_n2)
end

function produce_gene!(current_bees_n::Vector{Int}, bee_index::Int)
    # Increment the gene count for the specified bee
    current_bees_n[bee_index] += 1
end

function degenerate_gene!(current_bees_n::Vector{Int}, bee_index::Int)
    # Decrement the gene count for the specified bee if it's greater than zero
    if current_bees_n[bee_index] > 0
        current_bees_n[bee_index] -= 1
    end
end

function suppress_gene!(current_bees_q::Vector{Bool}, 
                        bees_suppression_starting_time::Vector{Float64}, 
                        bee_index::Int, current_time::Float64)
    # Suppress the gene for the specified bee and record the starting time
    current_bees_q[bee_index] = true
    bees_suppression_starting_time[bee_index] = current_time
end

function resolve_suppression!(current_bees_q::Vector{Bool},
                             bees_suppression_starting_time::Vector{Float64}, 
                             bee_index::Int)
    # Resolve suppression for bees that have exceeded the suppression period
    current_bees_q[bee_index] = false
    bees_suppression_starting_time[bee_index] = 0.0  # Reset suppression start time
end

function document_history!(results::SimulationResults, hive::Hive)
    # Record the current state and event counts in the history matrices
    time_index = floor(Int, hive.current_time / hive.config.record_history_interval) + 1
    
    # Make sure we don't exceed the allocated history size
    max_index = size(results.bees_n1_history, 2)
    if time_index <= max_index
        # Record current bee states
        results.bees_n1_history[:, time_index] = hive.current_bees_n1
        results.bees_n2_history[:, time_index] = hive.current_bees_n2
        results.bees_q1_history[:, time_index] = hive.current_bees_q1
        results.bees_q2_history[:, time_index] = hive.current_bees_q2
        
        # Record event counts for this epoch
        results.production_n1_history[:, time_index] = hive.current_epoch_production_n1
        results.production_n2_history[:, time_index] = hive.current_epoch_production_n2
        results.degeneration_n1_history[:, time_index] = hive.current_epoch_degeneration_n1
        results.degeneration_n2_history[:, time_index] = hive.current_epoch_degeneration_n2
        results.suppression_n1_history[:, time_index] = hive.current_epoch_suppression_n1
        results.suppression_n2_history[:, time_index] = hive.current_epoch_suppression_n2
        results.resolution_n1_history[:, time_index] = hive.current_epoch_resolution_n1
        results.resolution_n2_history[:, time_index] = hive.current_epoch_resolution_n2
        
        # Reset epoch counters for next epoch
        fill!(hive.current_epoch_production_n1, 0)
        fill!(hive.current_epoch_production_n2, 0)
        fill!(hive.current_epoch_degeneration_n1, 0)
        fill!(hive.current_epoch_degeneration_n2, 0)
        fill!(hive.current_epoch_suppression_n1, 0)
        fill!(hive.current_epoch_suppression_n2, 0)
        fill!(hive.current_epoch_resolution_n1, 0)
        fill!(hive.current_epoch_resolution_n2, 0)
    end
end

function draw_gillespie_time(total_propensity::Float64)::Float64
    # Draw a random time from an exponential distribution based on total propensity
    return -log(rand()) / total_propensity
end

function draw_event_index_from_rates(rates::Vector{Float64})::Int
    # Draw an event index based on the rates vector
    cumulative_rates = cumsum(rates)
    random_value = rand() * cumulative_rates[end]
    return findfirst(cumulative_rates .>= random_value)
end

function get_current_time(hive::Hive)::Float64
    # Get the current Gillespie time in the simulation
    return hive.current_time
end

function pair_from_index(interaction_index::Int, n_bees::Int)
    # figure out which "block" (first particle i) we are in
    i = div(interaction_index - 1, n_bees - 1) + 1
    
    # position inside this block
    pos_in_block = rem(interaction_index - 1, n_bees - 1) + 1
    
    # adjust for skipping j == i
    j = pos_in_block >= i ? pos_in_block + 1 : pos_in_block
    
    return i, j
end










function run_gillespie!(hive::Hive, verbose::Bool=true)::SimulationResults
    config = hive.config
    
    # Create simulation results with pre-allocated matrices
    results = SimulationResults(config)
    
    # Record initial state
    document_history!(results, hive)

    step = 0.5
    count = 1
    while hive.current_time < config.max_simulation_time

        if verbose && hive.current_time >= step * count
            println("Time: $(round(hive.current_time, digits=2)), Events: $(results.total_events)")
            count += 1
        end

        # Calculate production and degeneration rates
        production_rates_n1 = get_production_rates(hive.current_bees_q1, config.production_rate)
        production_rates_n2 = get_production_rates(hive.current_bees_q2, config.production_rate)
    
        degeneration_rates_n1 = get_degeneration_rates(hive.current_bees_n1, config.degeneration_rate)
        degeneration_rates_n2 = get_degeneration_rates(hive.current_bees_n2, config.degeneration_rate)
    
        # Calculate resolve suppression rates
        resolve_suppression_rates_q1 = get_resolve_suppression_rates(hive.current_bees_q1, 
            hive.bees_suppression_starting_time_q1, config, hive.current_time)
        resolve_suppression_rates_q2 = get_resolve_suppression_rates(hive.current_bees_q2, 
            hive.bees_suppression_starting_time_q2, config, hive.current_time)
    
        # Get interaction rates
        interaction_rates_n1, interaction_rates_n2 = get_interaction_rates(
            hive.current_bees_n1, hive.current_bees_n2, config)
        
        #println("interaction rates: $(interaction_rates_n1), interaction rates 2: $(interaction_rates_n2)")
    
        rates_vector = vcat(
            production_rates_n1,
            production_rates_n2,
            degeneration_rates_n1,
            degeneration_rates_n2,
            resolve_suppression_rates_q1,
            resolve_suppression_rates_q2,
            interaction_rates_n1,
            interaction_rates_n2
        )
        total_propensity = sum(rates_vector)
        if total_propensity == 0.0
            println("No more events can occur, exiting Gillespie loop.")
            break  # No more events can occur, exit the loop
        end

        # Draw the next Gillespie time
        hive.current_time += draw_gillespie_time(total_propensity)
        # Draw the event index based on the rates
        event_index = draw_event_index_from_rates(rates_vector)
        results.total_events += 1
        
        # Determine which event occurred based on the index
        if event_index <= config.n_bees
            bee_index = event_index
            produce_gene!(hive.current_bees_n1, bee_index)
            hive.current_epoch_production_n1[bee_index] += 1
            results.total_production_events_n1 += 1
        elseif event_index <= (2*config.n_bees)
            bee_index = event_index - config.n_bees
            produce_gene!(hive.current_bees_n2, bee_index)
            hive.current_epoch_production_n2[bee_index] += 1
            results.total_production_events_n2 += 1
        elseif event_index <= (3*config.n_bees)
            bee_index = event_index - 2*config.n_bees
            degenerate_gene!(hive.current_bees_n1, bee_index)
            hive.current_epoch_degeneration_n1[bee_index] += 1
            results.total_degeneration_events_n1 += 1
        elseif event_index <= (4*config.n_bees)
            bee_index = event_index - 3*config.n_bees
            degenerate_gene!(hive.current_bees_n2, bee_index)
            hive.current_epoch_degeneration_n2[bee_index] += 1
            results.total_degeneration_events_n2 += 1
        elseif event_index <= (5*config.n_bees)
            bee_index = event_index - 4*config.n_bees
            resolve_suppression!(hive.current_bees_q1, 
                hive.bees_suppression_starting_time_q1, bee_index)
            hive.current_epoch_resolution_n1[bee_index] += 1
            results.total_resolution_events_n1 += 1
        elseif event_index <= (6*config.n_bees)
            bee_index = event_index - 5*config.n_bees
            resolve_suppression!(hive.current_bees_q2, 
                hive.bees_suppression_starting_time_q2, bee_index)
            hive.current_epoch_resolution_n2[bee_index] += 1
            results.total_resolution_events_n2 += 1
        elseif (event_index <= (6*config.n_bees + config.n_bees * (config.n_bees - 1))) 
            pair_index = event_index - 6*config.n_bees
            subbee_index, dombee_index = pair_from_index(pair_index, config.n_bees) 
            suppress_gene!(hive.current_bees_q1, 
                hive.bees_suppression_starting_time_q1, subbee_index, hive.current_time)
            hive.current_epoch_suppression_n1[subbee_index] += 1
            results.total_suppression_events_n1 += 1
            println("total number of events: $(results.total_events), suppress n1")
        else
            pair_index = event_index - 6*config.n_bees - config.n_bees * (config.n_bees - 1)
            subbee_index, dombee_index = pair_from_index(pair_index, config.n_bees) 
            suppress_gene!(hive.current_bees_q2, 
                hive.bees_suppression_starting_time_q2, subbee_index, hive.current_time)
            hive.current_epoch_suppression_n2[subbee_index] += 1
            results.total_suppression_events_n2 += 1
            println("total number of events: $(results.total_events), suppress n2")
        end
        
        if (hive.current_time >= (hive.current_epoch + 1) * config.record_history_interval)
            hive.current_epoch += 1
            document_history!(results, hive)
        end
        
    end
    
    # Set final time and return results
    results.final_time = hive.current_time
    return results
end

# DataFrames conversion functions

function to_state_dataframe(results::SimulationResults)::DataFrame
    """Convert bee states (n1, n2, q1, q2) to a long-format DataFrame"""
    n_bees, n_times = size(results.bees_n1_history)
    config = results.config
    
    # Create time vector
    times = [i * config.record_history_interval for i in 0:(n_times-1)]
    
    # Pre-allocate vectors
    total_rows = n_bees * n_times
    bee_ids = Vector{Int}(undef, total_rows)
    time_vec = Vector{Float64}(undef, total_rows)
    n1_vec = Vector{Int}(undef, total_rows)
    n2_vec = Vector{Int}(undef, total_rows)
    q1_vec = Vector{Bool}(undef, total_rows)
    q2_vec = Vector{Bool}(undef, total_rows)
    
    # Fill vectors
    idx = 1
    for t in 1:n_times
        for bee in 1:n_bees
            bee_ids[idx] = bee
            time_vec[idx] = times[t]
            n1_vec[idx] = results.bees_n1_history[bee, t]
            n2_vec[idx] = results.bees_n2_history[bee, t]
            q1_vec[idx] = results.bees_q1_history[bee, t]
            q2_vec[idx] = results.bees_q2_history[bee, t]
            idx += 1
        end
    end
    
    return DataFrame(
        bee_id = bee_ids,
        time = time_vec,
        n1 = n1_vec,
        n2 = n2_vec,
        q1 = q1_vec,
        q2 = q2_vec
    )
end

function to_events_dataframe(results::SimulationResults)::DataFrame
    """Convert event counts to a long-format DataFrame"""
    n_bees, n_times = size(results.production_n1_history)
    config = results.config
    
    # Create time vector
    times = [i * config.record_history_interval for i in 0:(n_times-1)]
    
    # Pre-allocate vectors
    total_rows = n_bees * n_times
    bee_ids = Vector{Int}(undef, total_rows)
    time_vec = Vector{Float64}(undef, total_rows)
    prod_n1_vec = Vector{Int}(undef, total_rows)
    prod_n2_vec = Vector{Int}(undef, total_rows)
    deg_n1_vec = Vector{Int}(undef, total_rows)
    deg_n2_vec = Vector{Int}(undef, total_rows)
    supp_n1_vec = Vector{Int}(undef, total_rows)
    supp_n2_vec = Vector{Int}(undef, total_rows)
    res_n1_vec = Vector{Int}(undef, total_rows)
    res_n2_vec = Vector{Int}(undef, total_rows)
    
    # Fill vectors
    idx = 1
    for t in 1:n_times
        for bee in 1:n_bees
            bee_ids[idx] = bee
            time_vec[idx] = times[t]
            prod_n1_vec[idx] = results.production_n1_history[bee, t]
            prod_n2_vec[idx] = results.production_n2_history[bee, t]
            deg_n1_vec[idx] = results.degeneration_n1_history[bee, t]
            deg_n2_vec[idx] = results.degeneration_n2_history[bee, t]
            supp_n1_vec[idx] = results.suppression_n1_history[bee, t]
            supp_n2_vec[idx] = results.suppression_n2_history[bee, t]
            res_n1_vec[idx] = results.resolution_n1_history[bee, t]
            res_n2_vec[idx] = results.resolution_n2_history[bee, t]
            idx += 1
        end
    end
    
    return DataFrame(
        bee_id = bee_ids,
        time = time_vec,
        production_n1 = prod_n1_vec,
        production_n2 = prod_n2_vec,
        degeneration_n1 = deg_n1_vec,
        degeneration_n2 = deg_n2_vec,
        suppression_n1 = supp_n1_vec,
        suppression_n2 = supp_n2_vec,
        resolution_n1 = res_n1_vec,
        resolution_n2 = res_n2_vec
    )
end

function to_summary_dataframe(results::SimulationResults)::DataFrame
    """Convert simulation summary statistics to a DataFrame"""
    return DataFrame(
        parameter = ["n_bees", "max_simulation_time", "final_time", "total_events",
                    "production_rate", "degeneration_rate", "lambda_sensitivity", 
                    "time_period_suppression", "resolve_suppression_rate",
                    "total_production_n1", "total_production_n2",
                    "total_degeneration_n1", "total_degeneration_n2",
                    "total_suppression_n1", "total_suppression_n2",
                    "total_resolution_n1", "total_resolution_n2"],
        value = [results.config.n_bees, results.config.max_simulation_time, 
                results.final_time, results.total_events,
                results.config.production_rate, results.config.degeneration_rate,
                results.config.lambda_sensitivity, results.config.time_period_suppression,
                results.config.resolve_suppression_rate,
                results.total_production_events_n1, results.total_production_events_n2,
                results.total_degeneration_events_n1, results.total_degeneration_events_n2,
                results.total_suppression_events_n1, results.total_suppression_events_n2,
                results.total_resolution_events_n1, results.total_resolution_events_n2]
    )
end

function to_time_series_dataframe(results::SimulationResults)::DataFrame
    """Convert aggregated time series data to a DataFrame"""
    n_times = size(results.bees_n1_history, 2)
    config = results.config
    
    # Create time vector
    times = [i * config.record_history_interval for i in 0:(n_times-1)]
    
    # Aggregate across all bees for each time point
    total_n1 = [sum(results.bees_n1_history[:, t]) for t in 1:n_times]
    total_n2 = [sum(results.bees_n2_history[:, t]) for t in 1:n_times]
    total_q1 = [sum(results.bees_q1_history[:, t]) for t in 1:n_times]
    total_q2 = [sum(results.bees_q2_history[:, t]) for t in 1:n_times]
    
    total_prod_n1 = [sum(results.production_n1_history[:, t]) for t in 1:n_times]
    total_prod_n2 = [sum(results.production_n2_history[:, t]) for t in 1:n_times]
    total_deg_n1 = [sum(results.degeneration_n1_history[:, t]) for t in 1:n_times]
    total_deg_n2 = [sum(results.degeneration_n2_history[:, t]) for t in 1:n_times]
    total_supp_n1 = [sum(results.suppression_n1_history[:, t]) for t in 1:n_times]
    total_supp_n2 = [sum(results.suppression_n2_history[:, t]) for t in 1:n_times]
    total_res_n1 = [sum(results.resolution_n1_history[:, t]) for t in 1:n_times]
    total_res_n2 = [sum(results.resolution_n2_history[:, t]) for t in 1:n_times]
    
    return DataFrame(
        time = times,
        total_n1 = total_n1,
        total_n2 = total_n2,
        total_q1 = total_q1,
        total_q2 = total_q2,
        events_production_n1 = total_prod_n1,
        events_production_n2 = total_prod_n2,
        events_degeneration_n1 = total_deg_n1,
        events_degeneration_n2 = total_deg_n2,
        events_suppression_n1 = total_supp_n1,
        events_suppression_n2 = total_supp_n2,
        events_resolution_n1 = total_res_n1,
        events_resolution_n2 = total_res_n2
    )
end

function save_results_to_csv(results::SimulationResults, base_filename::String; 
                            output_dir::String=".", 
                            create_dir::Bool=true,
                            timestamp::Bool=false,
                            custom_suffix::String="",
                            basic_naming_convention::Bool=false)
    """Save all DataFrames to CSV files with specific directory and naming options
    
    Arguments:
    - results: SimulationResults object to save
    - base_filename: Base name for the files (without extension)
    - output_dir: Directory to save files (default: current directory)
    - create_dir: Whether to create the output directory if it doesn't exist
    - timestamp: Whether to add timestamp to filenames
    - custom_suffix: Custom suffix to add to filenames
    """
    
    # Create output directory if it doesn't exist and create_dir is true
    if create_dir && !isdir(output_dir)
        mkpath(output_dir)
        println("Created directory: $output_dir")
    end
    
    # Build filename with optional timestamp and custom suffix
    filename = base_filename
    if timestamp
        timestamp_str = Dates.format(now(), "yyyy-mm-dd_HH-MM-SS")
        filename = "$(filename)_$(timestamp_str)"
    end
    if !isempty(custom_suffix)
        filename = "$(filename)_$(custom_suffix)"
    end
    
    # Create full file paths
    states_path = joinpath(output_dir, "$(filename)_states.csv")
    events_path = joinpath(output_dir, "$(filename)_events.csv")
    summary_path = joinpath(output_dir, "$(filename)_summary.csv")
    timeseries_path = joinpath(output_dir, "$(filename)_timeseries.csv")

    if basic_naming_convention
        states_path = joinpath(output_dir, "states.csv")
        events_path = joinpath(output_dir, "events.csv")
        summary_path = joinpath(output_dir, "summary.csv")
        timeseries_path = joinpath(output_dir, "timeseries.csv")
    end
    
    # Create DataFrames
    states_df = to_state_dataframe(results)
    events_df = to_events_dataframe(results)
    summary_df = to_summary_dataframe(results)
    timeseries_df = to_time_series_dataframe(results)
    
    # Save to CSV files
    CSV.write(states_path, states_df)
    CSV.write(events_path, events_df)
    CSV.write(summary_path, summary_df)
    CSV.write(timeseries_path, timeseries_df)
    
    println("Results saved to:")
    println("  $states_path - Individual bee states over time")
    println("  $events_path - Individual bee event counts over time")
    println("  $summary_path - Simulation parameters and totals")
    println("  $timeseries_path - Aggregated population dynamics over time")
    
    return (states_df, events_df, summary_df, timeseries_df)
end

# Convenience function for basic saving (backward compatibility)
function save_results_to_csv(results::SimulationResults, base_filename::String)
    return save_results_to_csv(results, base_filename; output_dir=".")
end
