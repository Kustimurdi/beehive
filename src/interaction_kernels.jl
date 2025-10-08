const PREFACTOR_FUNCTIONS = Dict{Symbol, Function}(
    :standard_prefactor => (bee1_task_values, bee2_task_values, task_id) -> bee1_task_values[task_id] * bee2_task_values[task_id],
    :vector_product => (bee1_task_values, bee2_task_values, task_id) -> sum(bee1_task_values .* bee2_task_values),
    :ratios_product => (bee1_task_values, bee2_task_values, task_id) -> begin 
        total1, total2 = sum(bee1_task_values), sum(bee2_task_values)
        (bee1_task_values[task_id]/(total1 + 1e-9)) * (bee2_task_values[task_id]/(total2 + 1e-9))
    end
)

const SIGMOID_ARG_FUNCTIONS = Dict{Symbol, Function}(
    :difference => (bee1, bee2, task_id) -> bee2[task_id] - bee1[task_id],
    :ratio => (bee1, bee2, task_id) -> begin
        total1, total2 = sum(bee1), sum(bee2)
        (bee2[task_id]/(total2 + 1e-9)) - (bee1[task_id]/(total1 + 1e-9))
    end,
    :subtraction_of_rest => (bee1, bee2, task_id) -> begin
        total1, total2 = sum(bee1), sum(bee2)
        (bee2[task_id] - (total2 - bee2[task_id])) - (bee1[task_id] - (total1 - bee1[task_id]))
    end,
    :onesided_subtraction_of_rest => (bee1, bee2, task_id) -> begin
        total1 = sum(bee1)
        bee2[task_id] - (bee1[task_id] - (total1 - bee1[task_id]))
    end
)
