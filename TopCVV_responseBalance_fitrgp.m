function [Xs_new,index_record,details] = TopCVV_responseBalance_fitrgp( ...
    Xs,Ys,x_cand,x_m,x_v,gpOpts)
%TOPCVV_RESPONSEBALANCE_FITRGP Select the next input for train_surrogates.
% Rank only nonempty cells by LOO errors and MC coverage.
% Adjust response entropy weights by their coverage-weighted RMS LOO errors.
% The coverage weight and the original within-cell CVV weights are retained.
% details.SelectedCandidateIndex refers to the input candidate pool.

    if nargin < 6 || isempty(gpOpts)
        gpOpts = struct;
    end
    if ~isfield(gpOpts,'DistanceBatchSize')
        gpOpts.DistanceBatchSize = 5000;
    end
    validateattributes(Xs,{'numeric'},{'2d','real','finite','nonempty'});
    validateattributes(Ys,{'numeric'},{'2d','real','finite','nonempty'});
    validateattributes(x_cand,{'numeric'},{'2d','real','finite','nonempty'});
    [Ns,nVar] = size(Xs);
    Nr = size(Ys,2);
    if size(Ys,1) ~= Ns || size(x_cand,2) ~= nVar || Ns < 3
        error('TopCVV_responseBalance_fitrgp:Dimensions', ...
            'Require matching input/output dimensions and at least 3 samples.');
    end
    x_m = reshape(x_m,1,[]);
    x_v = reshape(x_v,1,[]);
    if numel(x_m) ~= nVar || numel(x_v) ~= nVar || ...
            any(~isfinite(x_m)) || any(~isfinite(x_v)) || any(x_v <= 0)
        error('TopCVV_responseBalance_fitrgp:Scaling', ...
            'x_m and x_v must match the input dimension; x_v must be positive.');
    end
    validateattributes(gpOpts.DistanceBatchSize,{'numeric'}, ...
        {'scalar','integer','positive','finite'});
    epsilon = 1e-12;

    % Do not re-evaluate an exact duplicate of an existing training site.
    eligible = ~ismember(x_cand,Xs,'rows');
    originalIndex = find(eligible);
    candidates = double(x_cand(eligible,:));
    Nc = size(candidates,1);
    if Nc == 0
        error('TopCVV_responseBalance_fitrgp:NoCandidate', ...
            'No unevaluated candidates remain in the candidate pool.');
    end

    %% 1. One independent full fitrgp model per response
    gpmodels = cell(1,Nr);
    for j = 1:Nr
        gpmodels{j} = fitFitrgpNoiseless(Xs,Ys(:,j),gpOpts);
    end

    %% 2. Original scaled Euclidean Voronoi assignment, in batches
    Xs_scaled = (Xs-x_m)./x_v;
    cand_scaled = (candidates-x_m)./x_v;
    cell_id = zeros(Nc,1);
    batchSize = gpOpts.DistanceBatchSize;
    for first = 1:batchSize:Nc
        ii = first:min(first+batchSize-1,Nc);
        D2 = zeros(numel(ii),Ns);
        for i = 1:Ns
            D2(:,i) = sum((cand_scaled(ii,:)-Xs_scaled(i,:)).^2,2);
        end
        [~,cell_id(ii)] = min(D2,[],2);
    end

    %% 3. LOO refits and the ORIGINAL response-range normalization
    responseRange = max(Ys,[],1)-min(Ys,[],1);
    responseRange(responseRange <= eps) = 1;
    loo_error = zeros(Ns,Nr);
    for i = 1:Ns
        keep = true(Ns,1);
        keep(i) = false;
        for j = 1:Nr
            looModel = fitFitrgpNoiseless(Xs(keep,:),Ys(keep,j),gpOpts);
            yLOO = predictFitrgpNoiseless(Xs(i,:),looModel);
            loo_error(i,j) = abs(Ys(i,j)-yLOO(1))/responseRange(j);
        end
    end
    % Preserve the original response weights used by within-cell CVV.
    [~,~,weights,~,normalizedLOO,entropy] = TOPSIS_entropy_fitrgp(loo_error,epsilon);

    cellCandidateCounts = accumarray(cell_id,1,[Ns,1]);
    cellCoverage = cellCandidateCounts/Nc;
    eligibleCells = find(cellCandidateCounts>0);
    eligibleLOO = loo_error(eligibleCells,:);
    eligibleCoverage = cellCoverage(eligibleCells);
    responseNeed = vecnorm(sqrt(eligibleCoverage).*eligibleLOO,2,1);
    rankingCriteria = [eligibleLOO,eligibleCoverage];
    [~,winner,rankingWeights,eligibleRC,normalizedCriteria,rankingEntropy,baseRankingWeights] = ...
        TOPSIS_entropy_fitrgp(rankingCriteria,epsilon,responseNeed);
    index_record = eligibleCells(winner);
    areaIndex = find(cell_id == index_record);

    %% 4. Original entropy-weighted variance criterion within the chosen cell
    area = candidates(areaIndex,:);
    predictive_variance = zeros(size(area,1),Nr);
    for j = 1:Nr
        [~,predictive_variance(:,j)] = ...
            predictFitrgpNoiseless(area,gpmodels{j});
    end
    variance_min = min(predictive_variance,[],1);
    variance_max = max(predictive_variance,[],1);
    normalized_variance = (predictive_variance-variance_min)./ ...
        (variance_max-variance_min+epsilon);
    acquisition = normalized_variance*weights(:);
    [~,selectedLocalIndex] = max(acquisition);
    selectedIndex = areaIndex(selectedLocalIndex);
    Xs_new = candidates(selectedIndex,:);

    if nargout >= 3
        details = struct;
        details.LOOError = loo_error;
        details.NormalizedLOOError = normalizedLOO;
        details.Entropy = entropy;
        details.Weights = weights;
        details.TOPSISScore = -inf(Ns,1);
        details.TOPSISScore(eligibleCells) = eligibleRC;
        details.RankingWeights = rankingWeights;
        details.BaseRankingWeights = baseRankingWeights;
        details.ResponseNeed = responseNeed;
        details.RankingEntropy = rankingEntropy;
        details.EligibleCells = eligibleCells;
        details.NormalizedRankingCriteria = normalizedCriteria;
        details.CellCandidateCounts = cellCandidateCounts;
        details.CellCoverage = cellCoverage;
        details.PredictiveVariance = predictive_variance;
        details.NormalizedVariance = normalized_variance;
        details.Acquisition = acquisition;
        details.SelectedCandidateIndex = originalIndex(selectedIndex);
    end
end

function [dscore,index,w,RC,stddata,H,baseWeights] = TOPSIS_entropy_fitrgp(X,epsilon,responseNeed)
%TOPSIS_entropy_fitrgp Entropy-weighted TOPSIS ranking for benefit-type criteria.
%
%   [dscore,index] = TOPSIS_entropy_fitrgp(X)
%   [dscore,index,w,RC,stddata,H,baseWeights] = TOPSIS_entropy_fitrgp(X,epsilon,responseNeed)
%
% Inputs
%   X       : n-by-m decision matrix. Each row is one Voronoi cell and
%             each column is the LOO error of one response. A larger value
%             indicates a stronger need for local refinement.
%   epsilon : small positive number used to avoid division by zero.
%   responseNeed : optional RMS LOO errors for the response criteria. The
%                  last criterion, coverage, keeps its base entropy weight.
%
% Outputs
%   dscore  : maximum relative-closeness coefficient.
%   index   : row index of the selected Voronoi cell.
%   w       : 1-by-m entropy weights for the criteria supplied by the caller.
%   RC      : n-by-1 relative-closeness coefficients.
%   stddata : response-wise min-max normalized decision matrix.
%   H       : 1-by-m Shannon entropy values.
%   baseWeights : entropy weights before the response error adjustment.
%
% The implementation follows:
%   ebar_ij = (e_ij-min_i(e_ij))/(max_i(e_ij)-min_i(e_ij)+epsilon)
%   q_ij    = (ebar_ij+epsilon)/sum_i(ebar_ij+epsilon)
%   w_j     = (1-H_j)/sum_j(1-H_j)

    if nargin < 2 || isempty(epsilon)
        epsilon = 1.0e-12;
    end

    validateattributes(X, {'numeric'}, {'2d','real','nonempty'}, mfilename, 'X', 1);
    validateattributes(epsilon, {'numeric'}, {'scalar','real','positive','finite'}, ...
        mfilename, 'epsilon', 2);

    if any(~isfinite(X(:)))
        error('TOPSIS_entropy_fitrgp:NonFiniteInput', 'X contains NaN or Inf values.');
    end

    data = double(X);
    [n,m] = size(data);

    % Response-wise min-max normalization, corresponding to Eq. (error_norm).
    data_min = min(data,[],1);
    data_max = max(data,[],1);
    stddata = (data-data_min)./(data_max-data_min+epsilon);

    if n == 1
        % Entropy is undefined for log(1); only one alternative exists.
        H = zeros(1,m);
        w = ones(1,m)/m;
        baseWeights = w;
        RC = 1;
        dscore = 1;
        index = 1;
        return;
    end

    % Shannon entropy and entropy weights.
    q = (stddata+epsilon)./sum(stddata+epsilon,1);
    H = -sum(q.*log(q),1)/log(n);
    H = min(max(H,0),1);  % suppress small floating-point excursions

    divergence = 1-H;
    if sum(divergence) <= epsilon
        % All criteria have no effective contrast; use equal weights.
        w = ones(1,m)/m;
    else
        w = divergence/sum(divergence);
    end

    baseWeights = w;
    if nargin >= 3
        responsePriority = w(1:end-1).*responseNeed;
        totalPriority = sum(responsePriority);
        if totalPriority > 0
            w(1:end-1) = (1-w(end)) * (responsePriority/totalPriority);
        end
    end

    weighted_data = stddata.*w;

    % All response-error indicators are benefit-type criteria.
    positive_ideal = max(weighted_data,[],1);
    negative_ideal = min(weighted_data,[],1);

    Dplus = sqrt(sum((weighted_data-positive_ideal).^2,2));
    Dminus = sqrt(sum((weighted_data-negative_ideal).^2,2));

    denominator = Dplus+Dminus;
    RC = Dminus./(denominator+epsilon);

    % If all alternatives coincide, assign the neutral closeness value 0.5.
    identical = denominator <= epsilon;
    RC(identical) = 0.5;

    [dscore,index] = max(RC);
end
