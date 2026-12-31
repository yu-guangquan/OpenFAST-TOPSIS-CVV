function model = fitFitrgpNoiseless(X,y,gpOpts)
%FITFITRGPNOISELESS fitrgp wrapper for deterministic, noise-free simulations.
%   model = fitFitrgpNoiseless(X,y,gpOpts)
%   Predictions in ORIGINAL units:
%       [mu,varLatent] = predictFitrgpNoiseless(Xnew,model);
%
% X is standardized internally by fitrgp. y is standardized explicitly using
% ONLY this fit's training data. Sigma is fixed, not estimated: its square is
% a small numerical diagonal term, NOT noise added to the observations.
% All LOO folds use this same function and refit kernel parameters.
%
% Defaults: ARD Gaussian kernel, constant trend, exact fit/prediction.
% train_surrogates sets KernelFunction to ardexponential for the study.
% Optional LengthScaleStarts=[0.3 1 3] enables deterministic multistart MLE.
% It also multiplies the work in every LOO fold; the default is one start.

    if nargin < 3 || isempty(gpOpts)
        gpOpts = struct;
    end
    defaults = struct( ...
        'KernelFunction','ardsquaredexponential', ...
        'Sigma',1e-5, ...
        'SigmaLowerBound',1e-12, ...
        'LengthScaleStarts',1, ...
        'PredictBatchSize',5000);
    names = fieldnames(defaults);
    for k = 1:numel(names)
        if ~isfield(gpOpts,names{k}) || isempty(gpOpts.(names{k}))
            gpOpts.(names{k}) = defaults.(names{k});
        end
    end

    validateattributes(X,{'numeric'},{'2d','real','finite','nonempty'}, ...
        mfilename,'X',1);
    validateattributes(y,{'numeric'},{'vector','real','finite','nonempty'}, ...
        mfilename,'y',2);
    X = double(X);
    y = double(y(:));
    d = size(X,2);

    kernel = validatestring(gpOpts.KernelFunction, ...
        {'ardsquaredexponential','ardmatern52', ...
         'ardmatern32','ardexponential'});
    validateattributes(gpOpts.Sigma,{'numeric'}, ...
        {'scalar','positive','real','finite'});
    validateattributes(gpOpts.SigmaLowerBound,{'numeric'}, ...
        {'scalar','positive','real','finite'});
    validateattributes(gpOpts.LengthScaleStarts,{'numeric'}, ...
        {'vector','positive','real','finite','nonempty'});
    validateattributes(gpOpts.PredictBatchSize,{'numeric'}, ...
        {'scalar','integer','positive','finite'});

    % fitrgp requires a tolerance above SigmaLowerBound even when Sigma is
    % fixed. Its documented tolerance for ConstantSigma=true is 1e-6.

    yMean = mean(y);
    yScale = std(y,0);
    if yScale == 0
        % Keep a valid scale for an exactly constant training response.
        % Still fit a GP; do NOT impose zero variance outside the data.
        yScale = max(1,abs(yMean));
    end
    if ~isfinite(yScale) || yScale <= 0
        error('fitFitrgpNoiseless:ResponseScale', ...
            'Unable to obtain a finite positive response scale.');
    end
    yStd = (y-yMean)/yScale;
    if any(~isfinite(yStd))
        error('fitFitrgpNoiseless:Standardization', ...
            'Response standardization produced a nonfinite value.');
    end

    starts = gpOpts.LengthScaleStarts(:);
    bestMdl = [];
    bestLL = -Inf;
    bestStart = NaN;
    fitFailures = cell(0,1);
    lastException = [];
    for k = 1:numel(starts)
        try
            candidateMdl = fitrgp(X,yStd, ...
                'KernelFunction',kernel, ...
                'KernelParameters',[starts(k)*ones(d,1);1], ...
                'BasisFunction','constant', ...
                'Standardize',true, ...
                'FitMethod','exact', ...
                'PredictMethod','exact', ...
                'Sigma',gpOpts.Sigma, ...
                'SigmaLowerBound',gpOpts.SigmaLowerBound, ...
                'ConstantSigma',true);

            % A fixed Sigma must remain fixed; do not silently accept a
            % different noise level if an installed MATLAB release resets it.
            sigmaTol = max(1e-12,1e-6*gpOpts.Sigma);
            if abs(candidateMdl.Sigma-gpOpts.Sigma) > sigmaTol
                error('fitFitrgpNoiseless:SigmaWasChanged', ...
                    'Requested Sigma=%.9g, but fitrgp returned %.9g.', ...
                    gpOpts.Sigma,candidateMdl.Sigma);
            end
            thisLL = candidateMdl.LogLikelihood;
            if ~isfinite(thisLL)
                error('fitFitrgpNoiseless:InvalidLikelihood', ...
                    'fitrgp returned a nonfinite log likelihood.');
            end
            if thisLL > bestLL
                bestMdl = candidateMdl;
                bestLL = thisLL;
                bestStart = k;
            end
        catch ME
            lastException = ME;
            fitFailures{end+1,1} = ME.message; %#ok<AGROW>
        end
    end
    if isempty(bestMdl)
        rethrow(lastException);
    end
    if ~isempty(fitFailures)
        warning('fitFitrgpNoiseless:FailedStart', ...
            '%d/%d GP starts failed. Best successful fit retained. First error: %s', ...
            numel(fitFailures),numel(starts),fitFailures{1});
    end

    model = struct;
    model.backend = 'fitrgp';
    model.gprMdl = bestMdl;
    model.yMean = yMean;
    model.yScale = yScale;
    model.nVar = d;
    model.gpOpts = gpOpts;
    model.bestStart = bestStart;
    model.logLikelihood = bestLL;
    model.numericalSigmaStandardized = bestMdl.Sigma;
    model.numericalSigmaOriginalUnits = yScale*bestMdl.Sigma;
    model.fitFailures = fitFailures;
    trainPredStd = predict(bestMdl,X);
    model.trainMaxAbsErrorStandardized = max(abs(trainPredStd(:)-yStd));
    model.trainMaxAbsError = yScale*model.trainMaxAbsErrorStandardized;
end
