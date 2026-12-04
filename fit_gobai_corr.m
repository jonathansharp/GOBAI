function model = fit_gobai_corr(pressures, oxy_deltas, breakpoint)
if ~isvector(pressures) || ~isvector(oxy_deltas) || ...
        numel(pressures) ~= numel(oxy_deltas)
    error('adjust_o2_data:InvalidFitData', ...
        'Pressures and oxygen deltas must be vectors of equal length.');
end
if ~isscalar(breakpoint) || ~isfinite(breakpoint)
    error('adjust_o2_data:InvalidBreakpoint', ...
        'The pressure breakpoint must be a finite scalar.');
end

pressures = pressures(:);
oxy_deltas = oxy_deltas(:);
valid = isfinite(pressures) & isfinite(oxy_deltas);
pressures = pressures(valid);
oxy_deltas = oxy_deltas(valid);
if ~any(pressures < breakpoint) || ~any(pressures > breakpoint)
    error('adjust_o2_data:BreakpointNeedsBothSides', ...
        'The breakpoint must have valid pressure data on both sides.');
end

d = pressures - breakpoint;
design = [ones(size(d)), min(d,0), max(d,0)];
if rank(design) < 3
    error('adjust_o2_data:InsufficientFitData', ...
        'The pressure data do not support fitting both segment slopes.');
end

% Constrain the profile to have a minimum at the breakpoint.
constraints = [0 1 0; 0 0 -1];
coefficients = lsqlin(design, oxy_deltas, constraints, [0; 0]);
model = struct('breakpoint', breakpoint, ...
    'coefficients', coefficients(:));
end