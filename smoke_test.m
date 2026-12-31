function smoke_test()
%SMOKE_TEST Exercise one TOPSIS-CVV step on synthetic data.
% Requires MATLAB and Statistics and Machine Learning Toolbox only.
% The test runs independently of openfast_config and train_surrogates.
% These artificial responses do not represent turbine simulations.

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
rng(42, 'twister');

% Ten training sites, seven inputs with different scales, three outputs.
mu = 1:7;
sd = [1 0.4 0.8 0.2 0.1 0.5 0.02];
Z = randn(10, 7);
X = mu + Z.*sd;
Y = [sin(Z(:,1)) + Z(:,2).*Z(:,3), ...
     Z(:,4).^2 + cos(Z(:,5)), Z(:,6) - Z(:,7).^2];

% Leave the last cell empty and include two already evaluated sites.
counts = (4:12)';
centres = repelem(X(1:9,:), counts, 1);
pool = [X([2 5],:); centres + 0.05*randn(size(centres)).*sd];
opts = struct('KernelFunction','ardexponential', ...
              'DistanceBatchSize',17, 'PredictBatchSize',3);
[xNext, cellID, d] = TopCVV_responseBalance_fitrgp(X,Y,pool,mu,sd,opts);

% Check the cell assignment and coverage independently of the GP fit.
tol = 1e-10;
assert(isequal(d.CellCandidateCounts, [counts; 0]));
assert(norm(d.CellCoverage - [counts; 0]/sum(counts), inf) < tol);
assert(isequal(d.EligibleCells, (1:9)'));
assert(isequal(size(d.LOOError), [10 3]) && all(isfinite(d.LOOError(:))));
assert(all(d.LOOError(:) >= 0));

% Response priorities change, but the coverage weight stays fixed.
need = sqrt(d.CellCoverage' * d.LOOError.^2);
assert(norm(d.ResponseNeed - need, inf) < tol);
base = d.BaseRankingWeights;
priority = base(1:3).*need;
expected = [(1-base(4))*priority/sum(priority), base(4)];
assert(norm(d.RankingWeights - expected, inf) < tol);
assert(all(d.Weights >= 0) && abs(sum(d.Weights)-1) < tol);

% Select the maximum acquisition in the winning nonempty cell.
assert(all(isfinite(d.TOPSISScore(1:9))));
[~, winner] = max(d.TOPSISScore);
assert(winner == cellID && cellID <= 9);
variance = d.PredictiveVariance;
assert(isequal(size(variance), [counts(cellID) 3]));
assert(all(isfinite(variance(:))) && all(variance(:) >= 0));
v = variance - min(variance,[],1);
score = (v./(max(v,[],1)+1e-12))*d.Weights(:);
assert(norm(score - d.Acquisition, inf) < tol);
[~, localIndex] = max(score);
row = 2 + sum(counts(1:cellID-1)) + localIndex;
assert(d.SelectedCandidateIndex == row && isequal(xNext, pool(row,:)));
assert(~ismember(xNext, X, 'rows'));
fprintf('TOPSIS-CVV smoke test passed (synthetic data).\n');
end
