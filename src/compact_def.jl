struct HiveConfig
    production_rate::Float64
    degeneration_rate::Float64
    interaction_rate::Float64
    lambda_sensitivity::Float64
    time_period_suppression::Float64
    resolve_suppression_rate::Float64
    n_bees::Int
    max_simulation_time::Float64  # Total simulation time instead of n_epochs
    record_history_interval::Float64  # Time interval for recording history
end

# Outer constructor for HiveConfig with validation/defaults
function HiveConfig(production_rate, degeneration_rate, interaction_rate, lambda_sensitivity, 
                   time_period_suppression, resolve_suppression_rate, 
                   n_bees, max_simulation_time; record_history_interval=1.0)
    return HiveConfig(production_rate, degeneration_rate, interaction_rate, lambda_sensitivity,
                     time_period_suppression, resolve_suppression_rate,
                     n_bees, max_simulation_time, record_history_interval)
end

# Struct to store simulation results and event counts
mutable struct SimulationResults
    # Historical data
    bees_n1_history::Matrix{Int}
    bees_n2_history::Matrix{Int}
    bees_q1_history::Matrix{Bool}
    bees_q2_history::Matrix{Bool}
    
    # Event count histories (per bee, per time step)
    production_n1_history::Matrix{Int}
    production_n2_history::Matrix{Int}
    degeneration_n1_history::Matrix{Int}
    degeneration_n2_history::Matrix{Int}
    suppression_n1_history::Matrix{Int}
    suppression_n2_history::Matrix{Int}
    resolution_n1_history::Matrix{Int}
    resolution_n2_history::Matrix{Int}
    
    # Total event counters (accumulated across all time)
    total_production_events_n1::Int
    total_production_events_n2::Int
    total_degeneration_events_n1::Int
    total_degeneration_events_n2::Int
    total_suppression_events_n1::Int
    total_suppression_events_n2::Int
    total_resolution_events_n1::Int
    total_resolution_events_n2::Int
    
    # Simulation metadata
    final_time::Float64
    total_events::Int
    config::HiveConfig  # Store the parameters used
end

# Constructor for SimulationResults with pre-allocated matrices
function SimulationResults(config::HiveConfig)
    n_bees = config.n_bees
    max_time = config.max_simulation_time
    record_interval = config.record_history_interval
    history_size = ceil(Int, max_time / record_interval) + 1
    
    return SimulationResults(
        zeros(Int, n_bees, history_size),     # bees_n1_history
        zeros(Int, n_bees, history_size),     # bees_n2_history
        fill(false, n_bees, history_size),    # bees_q1_history
        fill(false, n_bees, history_size),    # bees_q2_history
        zeros(Int, n_bees, history_size),     # production_n1_history
        zeros(Int, n_bees, history_size),     # production_n2_history
        zeros(Int, n_bees, history_size),     # degeneration_n1_history
        zeros(Int, n_bees, history_size),     # degeneration_n2_history
        zeros(Int, n_bees, history_size),     # suppression_n1_history
        zeros(Int, n_bees, history_size),     # suppression_n2_history
        zeros(Int, n_bees, history_size),     # resolution_n1_history
        zeros(Int, n_bees, history_size),     # resolution_n2_history
        0, 0, 0, 0, 0, 0, 0, 0,              # Total event counters (all zeros initially)
        0.0,                                  # final_time
        0,                                    # total_events
        config                                # config
    )
end

mutable struct Hive
    config::HiveConfig
    current_epoch::UInt32
    current_time::Float64
    current_bees_n1::Vector{Int}
    current_bees_n2::Vector{Int}
    current_bees_q1::Vector{Bool}
    current_bees_q2::Vector{Bool}
    bees_suppression_starting_time_q1::Vector{Float64}
    bees_suppression_starting_time_q2::Vector{Float64}
    
    # Event counters for current epoch (per bee)
    current_epoch_production_n1::Vector{Int}
    current_epoch_production_n2::Vector{Int}
    current_epoch_degeneration_n1::Vector{Int}
    current_epoch_degeneration_n2::Vector{Int}
    current_epoch_suppression_n1::Vector{Int}
    current_epoch_suppression_n2::Vector{Int}
    current_epoch_resolution_n1::Vector{Int}
    current_epoch_resolution_n2::Vector{Int}
end

# Outer constructor for Hive - initializes simulation state based on config
function Hive(config::HiveConfig)
    n_bees = config.n_bees
    
    return Hive(
        config,
        0,  # current_epoch
        0.0,  # current_time
        zeros(Int, n_bees),  # current_bees_n1
        zeros(Int, n_bees),  # current_bees_n2
        fill(false, n_bees),    # current_bees_q1
        fill(false, n_bees),    # current_bees_q2
        zeros(Float64, n_bees), # bees_suppression_starting_time_q1
        zeros(Float64, n_bees), # bees_suppression_starting_time_q2
        zeros(Int, n_bees),     # current_epoch_production_n1
        zeros(Int, n_bees),     # current_epoch_production_n2
        zeros(Int, n_bees),     # current_epoch_degeneration_n1
        zeros(Int, n_bees),     # current_epoch_degeneration_n2
        zeros(Int, n_bees),     # current_epoch_suppression_n1
        zeros(Int, n_bees),     # current_epoch_suppression_n2
        zeros(Int, n_bees),     # current_epoch_resolution_n1
        zeros(Int, n_bees)      # current_epoch_resolution_n2
    )
end

# Constructor with specific initial values for n1 and n2
function Hive(config::HiveConfig, initial_n1::Vector{Int}, initial_n2::Vector{Int})
    n_bees = config.n_bees
    
    # Validate input vectors
    if length(initial_n1) != n_bees || length(initial_n2) != n_bees
        throw(ArgumentError("Initial value vectors must have length equal to n_bees ($(n_bees))"))
    end
    
    return Hive(
        config,
        0,  # current_epoch
        0.0,  # current_time
        copy(initial_n1),       # current_bees_n1
        copy(initial_n2),       # current_bees_n2
        fill(false, n_bees),    # current_bees_q1
        fill(false, n_bees),    # current_bees_q2
        zeros(Float64, n_bees), # bees_suppression_starting_time_q1
        zeros(Float64, n_bees), # bees_suppression_starting_time_q2
        zeros(Int, n_bees),     # current_epoch_production_n1
        zeros(Int, n_bees),     # current_epoch_production_n2
        zeros(Int, n_bees),     # current_epoch_degeneration_n1
        zeros(Int, n_bees),     # current_epoch_degeneration_n2
        zeros(Int, n_bees),     # current_epoch_suppression_n1
        zeros(Int, n_bees),     # current_epoch_suppression_n2
        zeros(Int, n_bees),     # current_epoch_resolution_n1
        zeros(Int, n_bees)      # current_epoch_resolution_n2
    )
end

# Constructor with random initialization
function Hive(config::HiveConfig, init_type::Symbol, min_val::Integer=0, max_val::Integer=10)
    n_bees = config.n_bees
    
    # Initialize based on type
    if init_type == :zeros
        initial_n1 = zeros(Int, n_bees)
        initial_n2 = zeros(Int, n_bees)
    elseif init_type == :random
        initial_n1 = Int.(rand(min_val:max_val, n_bees))
        initial_n2 = Int.(rand(min_val:max_val, n_bees))
    else
        throw(ArgumentError("init_type must be :zeros or :random"))
    end
    
    return Hive(
        config,
        0,  # current_epoch
        0.0,  # current_time
        initial_n1,             # current_bees_n1
        initial_n2,             # current_bees_n2
        fill(false, n_bees),    # current_bees_q1
        fill(false, n_bees),    # current_bees_q2
        zeros(Float64, n_bees), # bees_suppression_starting_time_q1
        zeros(Float64, n_bees), # bees_suppression_starting_time_q2
        zeros(Int, n_bees),     # current_epoch_production_n1
        zeros(Int, n_bees),     # current_epoch_production_n2
        zeros(Int, n_bees),     # current_epoch_degeneration_n1
        zeros(Int, n_bees),     # current_epoch_degeneration_n2
        zeros(Int, n_bees),     # current_epoch_suppression_n1
        zeros(Int, n_bees),     # current_epoch_suppression_n2
        zeros(Int, n_bees),     # current_epoch_resolution_n1
        zeros(Int, n_bees)      # current_epoch_resolution_n2
    )
end








# Container struct for HiveConfig parameters with default values
struct HiveConfigParams
    production_rate::Float64
    degeneration_rate::Float64
    interaction_rate::Float64
    lambda_sensitivity::Float64
    time_period_suppression::Float64
    resolve_suppression_rate::Float64
    n_bees::Int
    max_simulation_time::Float64
    record_history_interval::Float64
end

# Constructor with default values
function HiveConfigParams(;
    production_rate::Float64 = 0.1,
    degeneration_rate::Float64 = 0.05,
    interaction_rate::Float64 = 0.01,
    lambda_sensitivity::Float64 = 1.0,
    time_period_suppression::Float64 = 2.0,
    resolve_suppression_rate::Float64 = 0.1,
    n_bees::Int = 100,
    max_simulation_time::Float64 = 100.0,
    record_history_interval::Float64 = 1.0
)
    return HiveConfigParams(
        production_rate,
        degeneration_rate,
        interaction_rate,
        lambda_sensitivity,
        time_period_suppression,
        resolve_suppression_rate,
        n_bees,
        max_simulation_time,
        record_history_interval
    )
end

# Function to convert container to HiveConfig
function create_hive_config(params::HiveConfigParams)::HiveConfig
    return HiveConfig(
        params.production_rate,
        params.degeneration_rate,
        params.interaction_rate,
        params.lambda_sensitivity,
        params.time_period_suppression,
        params.resolve_suppression_rate,
        params.n_bees,
        params.max_simulation_time,
        params.record_history_interval
    )
end

