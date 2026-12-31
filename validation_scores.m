function [scores,pred] = validation_scores(modelFile,validationFile)
%VALIDATION_SCORES Evaluate the final three models on independent OpenFAST data.
% Inputs are paths returned by train_surrogates and generate_validation.
% The columns of pred follow the order of the rows in scores.
H = load(modelFile,'gpmodels','physicsSignature','responseNames','responseUnits','Xs');
V = load(validationFile,'x_ver','y_ver','physicsSignature','responseNames','responseUnits');
if ~isequaln(H.physicsSignature,V.physicsSignature) || ...
        ~isequal(H.responseNames(:),V.responseNames(:)) || ...
        ~isequal(H.responseUnits(:),V.responseUnits(:))
    error('OpenFASTCVV:Mismatch','Training and validation metadata must match.');
end
validateattributes(V.x_ver,{'numeric'},{'real','finite','size',[1000 7]});
validateattributes(V.y_ver,{'numeric'},{'real','finite','size',[1000 3]});
if any(ismember(V.x_ver,H.Xs,'rows'))
    error('OpenFASTCVV:Overlap','Validation inputs overlap with training inputs.');
end
pred = zeros(size(V.y_ver));
for k = 1:3
    pred(:,k) = predictFitrgpNoiseless(V.x_ver,H.gpmodels{k});
end
observed = double(V.y_ver);
residual = observed - pred;
span = max(observed,[],1) - min(observed,[],1);
if any(span <= 0)
    error('OpenFASTCVV:Constant','Cannot score a constant validation response.');
end
rmse = sqrt(mean(residual.^2,1));
r2 = 1 - sum(residual.^2,1)./sum((observed-mean(observed,1)).^2,1);
scores = table(string(H.responseNames(:)),string(H.responseUnits(:)), ...
    rmse', (rmse./span)', r2', 'VariableNames', ...
    {'Response','Unit','RMSE','NRMSE','R2'});
end
