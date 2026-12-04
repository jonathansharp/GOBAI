function correction = apply_gobai_corr(model, input_pressures)
if ~isstruct(model) || ~isfield(model,'breakpoint') || ...
        ~isfield(model,'coefficients') || numel(model.coefficients) ~= 3
    error('adjust_o2_data:InvalidCorrectionModel', ...
        'Expected a model returned by fit_pressure_correction.');
end

d = input_pressures - model.breakpoint;
coefficients = model.coefficients(:);
correction = coefficients(1) + coefficients(2).*min(d,0) + ...
    coefficients(3).*max(d,0);
end