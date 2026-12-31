function y = run_nominal()
%RUN_NOMINAL Evaluate a single parked case at the seven input means.
% Returns [min TipClrnc (m), max horizontal displacement (m), max MSL moment (kN-m)].
[cfg,mu] = openfast_config();
y = evaluateOpenFASTPoint(mu,cfg,'nominal parked case');
assert(isequal(size(y),[1 3]) && all(isfinite(y)));
end
