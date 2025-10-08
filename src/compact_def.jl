"""
    nHiveConfig

Configuration struct for multi-task hive simulation with flexible number of tasks/queen genes.

# Fields
- `production_rate::Float64`: Rate at which bees produce task-specific substances
- `degeneration_rate::Float64`: Rate at which task substances degenerate naturally
- `interaction_rate::Float64`: Rate of bee-to-bee interactions affecting task expression
- `lambda_sensitivity::Float64`: Sensitivity parameter for interaction strength
- `time_period_suppression::Float64`: Duration of suppression periods
- `resolve_suppression_rate::Float64`: Rate at which suppression resolves
- `n_bees::Int`: Number of bees in the hive
- `max_simulation_time::Float64`: Total simulation time (replaces epoch-based approach)
- `n_tasks::Int`: Number of tasks/queen genes that bees can work on
- `interaction_kernel_prefactor_type::Symbol`: Type of interaction kernel prefactor
- `interaction_kernel_heaviside_arg_type::Symbol`: Type of Heaviside argument in interaction kernel
- `record_history_interval::Float64`: Time interval for recording simulation history
"""
struct nHiveConfig
    production_rate::Float64
    degeneration_rate::Float64
    interaction_rate::Float64
    lambda_sensitivity::Float64
    time_period_suppression::Float64
    resolve_suppression_rate::Float64
    n_bees::Int
    max_simulation_time::Float64  # Total simulation time instead of n_epochs
    n_tasks::Int
    interaction_kernel_prefactor_type::Symbol
    interaction_kernel_heaviside_arg_type::Symbol
    record_history_interval::Float64  # Time interval for recording history
end

"""
    nHiveConfig(production_rate, degeneration_rate, interaction_rate, lambda_sensitivity, 
               time_period_suppression, resolve_suppression_rate, 
               n_bees, max_simulation_time, n_tasks, interaction_kernel_prefactor_type, 
               interaction_kernel_heaviside_arg_type; record_history_interval=1.0)

Outer constructor for nHiveConfig with validation and optional keyword argument for recording interval.

Validates that all parameters are within reasonable ranges before creating the configuration.
"""
function nHiveConfig(production_rate, degeneration_rate, interaction_rate, lambda_sensitivity, 
                   time_period_suppression, resolve_suppression_rate, 
                   n_bees, max_simulation_time, n_tasks, interaction_kernel_prefactor_type, interaction_kernel_heaviside_arg_type; record_history_interval=1.0)
    
    # Validate rates (must be non-negative)
    production_rate >= 0 || throw(ArgumentError("production_rate must be non-negative, got $production_rate"))
    degeneration_rate >= 0 || throw(ArgumentError("degeneration_rate must be non-negative, got $degeneration_rate"))
    interaction_rate >= 0 || throw(ArgumentError("interaction_rate must be non-negative, got $interaction_rate"))
    resolve_suppression_rate >= 0 || throw(ArgumentError("resolve_suppression_rate must be non-negative, got $resolve_suppression_rate"))
    
    # Validate sensitivity and time parameters (must be positive)
    lambda_sensitivity > 0 || throw(ArgumentError("lambda_sensitivity must be positive, got $lambda_sensitivity"))
    time_period_suppression > 0 || throw(ArgumentError("time_period_suppression must be positive, got $time_period_suppression"))
    max_simulation_time > 0 || throw(ArgumentError("max_simulation_time must be positive, got $max_simulation_time"))
    record_history_interval > 0 || throw(ArgumentError("record_history_interval must be positive, got $record_history_interval"))
    
    # Validate counts (must be positive integers)
    n_bees > 0 || throw(ArgumentError("n_bees must be positive, got $n_bees"))
    n_tasks > 0 || throw(ArgumentError("n_tasks must be positive, got $n_tasks"))
    
    # Validate reasonable ranges
    n_bees <= 10000 || throw(ArgumentError("n_bees seems unreasonably large (>10000), got $n_bees"))
    n_tasks <= 1000 || throw(ArgumentError("n_tasks seems unreasonably large (>1000), got $n_tasks"))
    max_simulation_time <= 1e6 || throw(ArgumentError("max_simulation_time seems unreasonably large (>1e6), got $max_simulation_time"))
    
    # Validate recording interval vs simulation time
    record_history_interval <= max_simulation_time || throw(ArgumentError("record_history_interval ($record_history_interval) cannot be larger than max_simulation_time ($max_simulation_time)"))
    
    return nHiveConfig(production_rate, degeneration_rate, interaction_rate, lambda_sensitivity,
                     time_period_suppression, resolve_suppression_rate,
                     n_bees, max_simulation_time, n_tasks, interaction_kernel_prefactor_type, interaction_kernel_heaviside_arg_type, record_history_interval)
end

"""
    nSimulationResults

Mutable struct to store all simulation results and history for multi-task hive simulation.

# Fields
## Historical Data
- `bees_tasks_history::Array{Int, 3}`: Task values for each bee over time (n_bees × n_tasks × time_steps)
- `bees_suppression_history::Array{Bool, 3}`: Suppression status for each bee over time

## Event Count Histories  
- `production_count_history::Array{Int, 3}`: Production events per bee, task, and time step
- `degeneration_count_history::Array{Int, 3}`: Degeneration events per bee, task, and time step
- `suppression_count_history::Array{Int, 3}`: Suppression events per bee, task, and time step
- `resolution_count_history::Array{Int, 3}`: Resolution events per bee, task, and time step

## Total Event Counters
- `total_production_events::Vector{Int}`: Total production events per task (accumulated across all time)
- `total_degeneration_events::Vector{Int}`: Total degeneration events per task
- `total_suppression_events::Vector{Int}`: Total suppression events per task
- `total_resolution_events::Vector{Int}`: Total resolution events per task

## Simulation Metadata
- `final_time::Float64`: Final simulation time reached
- `total_events::Int`: Total number of events in the simulation
- `config::nHiveConfig`: Configuration parameters used for this simulation
"""
mutable struct nSimulationResults
    # Historical data
    bees_tasks_history::Array{Int, 3}
    bees_suppression_history::Array{Bool, 3}
    
    # Event count histories (per bee, per task, per time step)
    production_count_history::Array{Int, 3}
    degeneration_count_history::Array{Int, 3}
    suppression_count_history::Array{Int, 3}
    resolution_count_history::Array{Int, 3}
    
    # Total event counters (accumulated across all time)
    total_production_events::Vector{Int} # for all tasks
    total_degeneration_events::Vector{Int}
    total_suppression_events::Vector{Int}
    total_resolution_events::Vector{Int}
    
    # Simulation metadata
    final_time::Float64
    total_events::Int
    config::nHiveConfig  # Store the parameters used
end

"""
    nSimulationResults(config::nHiveConfig)

Constructor for nSimulationResults that pre-allocates all arrays based on configuration parameters.

# Arguments
- `config::nHiveConfig`: Configuration containing n_bees, n_tasks, simulation time, and recording interval

# Returns
- `nSimulationResults`: Fully initialized results struct with pre-allocated arrays

The constructor calculates the required history size based on `max_simulation_time` and 
`record_history_interval`, then initializes all arrays with appropriate dimensions and default values.
"""
# Constructor for SimulationResults with pre-allocated matrices
function nSimulationResults(config::nHiveConfig)
    n_bees = config.n_bees
    n_tasks = config.n_tasks
    max_time = config.max_simulation_time
    record_interval = config.record_history_interval
    history_size = ceil(Int, max_time / record_interval) + 1
    
    return nSimulationResults(
        fill(-1, n_bees, n_tasks, history_size),        # bees_tasks_history
        fill(false, n_bees, n_tasks, history_size),     # bees_suppression_history
        zeros(Int, n_bees, n_tasks, history_size),      # production_count_history
        zeros(Int, n_bees, n_tasks, history_size),      # degeneration_count_history
        zeros(Int, n_bees, n_tasks, history_size),
        zeros(Int, n_bees, n_tasks, history_size),
        zeros(Int, n_tasks),
        zeros(Int, n_tasks),
        zeros(Int, n_tasks),
        zeros(Int, n_tasks),
        0.0,
        0,
        config
    )
end

"""
    nHive

Mutable struct representing the current state of a multi-task hive during simulation.

# Fields
## Core State
- `config::nHiveConfig`: Configuration parameters for this hive
- `current_epoch::UInt32`: Current epoch number in the simulation
- `current_time::Float64`: Current simulation time

## Task State Arrays (n_bees × n_tasks)
- `current_task_values::Array{Int, 2}`: Current task substance levels for each bee and task
- `current_suppression_values::Array{Bool, 2}`: Current suppression status for each bee and task
- `suppression_starting_times::Array{Float64, 2}`: Time when suppression started for each bee and task

## Event Counters (n_bees × n_tasks)
- `current_epoch_production_count::Array{Int, 2}`: Production events in current epoch
- `current_epoch_degeneration_count::Array{Int, 2}`: Degeneration events in current epoch
- `current_epoch_suppression_count::Array{Int, 2}`: Suppression events in current epoch
- `current_epoch_resolution_count::Array{Int, 2}`: Resolution events in current epoch

All arrays are sized according to `n_bees` and `n_tasks` from the configuration.
"""
mutable struct nHive
    config::nHiveConfig
    current_epoch::UInt32
    current_time::Float64
    current_task_values::Array{Int, 2}
    current_suppression_values::Array{Bool, 2}
    suppression_starting_times::Array{Float64, 2}
    
    # Event counters for current epoch (per bee)
    current_epoch_production_count::Array{Int, 2}
    current_epoch_degeneration_count::Array{Int, 2}
    current_epoch_suppression_count::Array{Int, 2}
    current_epoch_resolution_count::Array{Int, 2}
end

"""
    nHive(config::nHiveConfig)

Constructor for nHive that initializes the simulation state based on configuration parameters.

# Arguments
- `config::nHiveConfig`: Configuration containing n_bees, n_tasks, and other simulation parameters

# Returns
- `nHive`: Initialized hive with all arrays properly sized and zeroed

Initializes:
- All task values to 0
- All suppression values to false
- All suppression starting times to 0.0
- All event counters to 0
- Current epoch to 0
- Current time to 0.0
"""
# Outer constructor for Hive - initializes simulation state based on config
function nHive(config::nHiveConfig)
    n_bees = config.n_bees
    n_tasks = config.n_tasks
    
    return nHive(
        config,
        0,                                  # curent_epoch
        0.0,                                # current_time
        zeros(Int, n_bees, n_tasks),        # current_task_values
        fill(false, n_bees, n_tasks),       # current_suppression_values
        zeros(Float64, n_bees, n_tasks),    # suppression_starting_times
        zeros(Int, n_bees, n_tasks),        # current_epoch_production_count
        zeros(Int, n_bees, n_tasks),        # current_epoch_degeneration_count
        zeros(Int, n_bees, n_tasks),        # current_epoch_suppression_count
        zeros(Int, n_bees, n_tasks)         # current_epoch_resolution_count
    )
    
end
    







"""
    nHiveConfigParams

Container struct for HiveConfig parameters with default values, designed for easy parameter sweeps
and configuration management.

# Fields
All fields match those in `nHiveConfig` but this struct provides a convenient way to set defaults
and create configurations through keyword arguments.

# Default Values
- `production_rate = 0.1`
- `degeneration_rate = 0.05`
- `interaction_rate = 0.01`
- `lambda_sensitivity = 1.0`
- `time_period_suppression = 2.0`
- `resolve_suppression_rate = 0.1`
- `n_bees = 10`
- `max_simulation_time = 100.0`
- `n_tasks = 5`
- `interaction_kernel_prefactor_type = :standard_prefactor`
- `interaction_kernel_heaviside_arg_type = :standard_heaviside_arg`
- `record_history_interval = 1.0`
"""
# Container struct for HiveConfig parameters with default values
struct nHiveConfigParams
    production_rate::Float64
    degeneration_rate::Float64
    interaction_rate::Float64
    lambda_sensitivity::Float64
    time_period_suppression::Float64
    resolve_suppression_rate::Float64
    n_bees::Int
    max_simulation_time::Float64
    n_tasks::Int
    interaction_kernel_prefactor_type::Symbol
    interaction_kernel_heaviside_arg_type::Symbol
    record_history_interval::Float64
end

"""
    nHiveConfigParams(; kwargs...)

Constructor for nHiveConfigParams with keyword arguments, default values, and validation.

# Keyword Arguments
All parameters from `nHiveConfig` can be specified as keyword arguments.
Unspecified parameters will use the default values documented in the struct.

Validates that all parameters are within reasonable ranges before creating the configuration.

# Example
```julia
# Use defaults
params = nHiveConfigParams()

# Override specific parameters
params = nHiveConfigParams(n_bees=20, n_tasks=3, production_rate=0.2)
```
"""
# Constructor with default values
function nHiveConfigParams(;
    production_rate::Float64 = 0.1,
    degeneration_rate::Float64 = 0.05,
    interaction_rate::Float64 = 0.01,
    lambda_sensitivity::Float64 = 1.0,
    time_period_suppression::Float64 = 2.0,
    resolve_suppression_rate::Float64 = 0.1,
    n_bees::Int = 10,
    max_simulation_time::Float64 = 100.0,
    n_tasks::Int = 5,
    interaction_kernel_prefactor_type::Symbol = :standard_prefactor,
    interaction_kernel_heaviside_arg_type::Symbol = :standard_heaviside_arg,
    record_history_interval::Float64 = 1.0
)
    # Validate rates (must be non-negative)
    production_rate >= 0 || throw(ArgumentError("production_rate must be non-negative, got $production_rate"))
    degeneration_rate >= 0 || throw(ArgumentError("degeneration_rate must be non-negative, got $degeneration_rate"))
    interaction_rate >= 0 || throw(ArgumentError("interaction_rate must be non-negative, got $interaction_rate"))
    resolve_suppression_rate >= 0 || throw(ArgumentError("resolve_suppression_rate must be non-negative, got $resolve_suppression_rate"))
    
    # Validate sensitivity and time parameters (must be positive)
    lambda_sensitivity > 0 || throw(ArgumentError("lambda_sensitivity must be positive, got $lambda_sensitivity"))
    time_period_suppression > 0 || throw(ArgumentError("time_period_suppression must be positive, got $time_period_suppression"))
    max_simulation_time > 0 || throw(ArgumentError("max_simulation_time must be positive, got $max_simulation_time"))
    record_history_interval > 0 || throw(ArgumentError("record_history_interval must be positive, got $record_history_interval"))
    
    # Validate counts (must be positive integers)
    n_bees > 0 || throw(ArgumentError("n_bees must be positive, got $n_bees"))
    n_tasks > 0 || throw(ArgumentError("n_tasks must be positive, got $n_tasks"))
    
    # Validate reasonable ranges
    n_bees <= 10000 || throw(ArgumentError("n_bees seems unreasonably large (>10000), got $n_bees"))
    n_tasks <= 1000 || throw(ArgumentError("n_tasks seems unreasonably large (>1000), got $n_tasks"))
    max_simulation_time <= 1e6 || throw(ArgumentError("max_simulation_time seems unreasonably large (>1e6), got $max_simulation_time"))
    
    # Validate recording interval vs simulation time
    record_history_interval <= max_simulation_time || throw(ArgumentError("record_history_interval ($record_history_interval) cannot be larger than max_simulation_time ($max_simulation_time)"))
    
    return nHiveConfigParams(
        production_rate,
        degeneration_rate,
        interaction_rate,
        lambda_sensitivity,
        time_period_suppression,
        resolve_suppression_rate,
        n_bees,
        max_simulation_time,
        n_tasks,
        interaction_kernel_prefactor_type,
        interaction_kernel_heaviside_arg_type,
        record_history_interval
    )
end

"""
    create_nhive_config(params::nHiveConfigParams) -> nHiveConfig

Convert an nHiveConfigParams container to an nHiveConfig struct with validation.

# Arguments
- `params::nHiveConfigParams`: Parameter container with configuration values

# Returns  
- `nHiveConfig`: Configuration struct ready for simulation

# Example
```julia
params = nHiveConfigParams(n_bees=20, n_tasks=3)
config = create_nhive_config(params)
hive = nHive(config)
```

Note: This function leverages the validation in the nHiveConfig constructor,
so any validation errors will be caught during the conversion.
"""
# Function to convert container to HiveConfig
function create_nhive_config(params::nHiveConfigParams)::nHiveConfig
    return nHiveConfig(
        params.production_rate,
        params.degeneration_rate,
        params.interaction_rate,
        params.lambda_sensitivity,
        params.time_period_suppression,
        params.resolve_suppression_rate,
        params.n_bees,
        params.max_simulation_time,
        params.n_tasks,
        params.interaction_kernel_prefactor_type,
        params.interaction_kernel_heaviside_arg_type,
        record_history_interval=params.record_history_interval
    )
end
