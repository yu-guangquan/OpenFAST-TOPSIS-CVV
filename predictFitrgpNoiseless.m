function [yMean,yVariance,yStd] = predictFitrgpNoiseless(Xnew,model)
%PREDICTFITRGPNOISELESS Predict a wrapped fitrgp model in original units.
%   Use the model returned by fitFitrgpNoiseless in train_surrogates.
%   yMean = predictFitrgpNoiseless(Xnew,model)
%   [yMean,yVariance,yStd] = predictFitrgpNoiseless(Xnew,model)
%
% IMPORTANT: the SECOND output is LATENT FUNCTION VARIANCE (not std).
% fitrgp/predict returns RESPONSE std. For the exact model with fixed Sigma:
%   variance_f = max(response_std.^2 - model.gprMdl.Sigma^2, 0).
% Scaling back to physical units multiplies variance by model.yScale^2.
% The numerical diagonal term is retained in training; only its predictive
% observation-noise contribution is subtracted here.
%
% Original-data sources for API behavior:
% https://www.mathworks.com/help/stats/regressiongp.predict.html
% https://www.mathworks.com/help/stats/exact-gpr-method.html

    if ~isstruct(model) || ~all(isfield(model, ...
            {'backend','gprMdl','yMean','yScale','nVar','gpOpts'})) || ...
            ~strcmp(model.backend,'fitrgp')
        error('predictFitrgpNoiseless:ModelType', ...
            'model must be a structure returned by fitFitrgpNoiseless.');
    end
    validateattributes(Xnew,{'numeric'},{'2d','real','finite'}, ...
        mfilename,'Xnew',1);
    if size(Xnew,2) ~= model.nVar
        error('predictFitrgpNoiseless:DimensionMismatch', ...
            'Xnew must have %d columns.',model.nVar);
    end
    Xnew = double(Xnew);
    nNew = size(Xnew,1);
    yMean = zeros(nNew,1);
    yVariance = zeros(nNew,1);
    yStd = zeros(nNew,1);
    batchSize = model.gpOpts.PredictBatchSize;
    sigma2 = model.gprMdl.Sigma^2;

    for first = 1:batchSize:nNew
        ii = first:min(first+batchSize-1,nNew);
        if nargout >= 2
            [muZ,responseStdZ] = predict(model.gprMdl,Xnew(ii,:));
            latentVarZ = max(responseStdZ(:).^2-sigma2,0);
            yVariance(ii) = model.yScale^2*latentVarZ;
        else
            muZ = predict(model.gprMdl,Xnew(ii,:));
        end
        yMean(ii) = model.yMean + model.yScale*muZ(:);
    end
    if any(~isfinite(yMean)) || (nargout >= 2 && any(~isfinite(yVariance)))
        error('predictFitrgpNoiseless:NonfinitePrediction', ...
            'The GP returned a nonfinite prediction or variance.');
    end
    if nargout >= 3
        yStd = sqrt(yVariance);
    end
end
