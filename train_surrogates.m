function resultFile = train_dlc62a()
%TRAIN_DLC62A Train three TOPSIS-CVV surrogates, resuming if possible.
% Return the full path to the final MAT file. The independent validation
% set is optional and never enters candidate ranking or selection.
% Nonempty-cell TOPSIS preserves the dynamic coverage weight and scales
% response priorities by their coverage-weighted RMS LOO errors.
% The N1000 set is used for reporting; CVV keeps its original weights.

[cfg,X_m,X_cov] = dlc62a_config();
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
if exist('fitrgp','file') ~= 2
    error('fitrgp is unavailable. Statistics and Machine Learning Toolbox is required.');
end
if exist('uqlab','file') ~= 2
    error('UQLab not found on MATLAB path.');
end
uqlab;
rng(0,'twister');
% ---------------- fitrgp: noise-free simulation settings -----------------
modelBackend = 'fitrgp';
gpOpts.KernelFunction = 'ardexponential'; % ARD exponential (NOT Matern or squared exponential)
% Alternative kernels: 'ardmatern52' or 'ardmatern32'. Changing the kernel
% requires a separate run/output folder; do not mix checkpoint histories.
gpOpts.Sigma = 1e-5;                % fixed std in standardized-response units
gpOpts.SigmaLowerBound = 1e-12;     % explicitly override the default lower bound
gpOpts.LengthScaleStarts = 1;      % optional multistart: [0.3 1 3]
gpOpts.PredictBatchSize = 5000;
gpOpts.DistanceBatchSize = 5000;
gpOpts.ImplementationVersion = 1;
% Sigma^2=1e-10 is a numerical diagonal term. No noise is added to Ys.
% Kernel parameters and the constant trend ARE fitted; Sigma is NOT fitted.

SS_cand = 1e5;
SS_ini = 10;
maxn = 100;
N_response = 3;
% Use a new run label to start a separate training history.
label = 1;
responseNames = { ...
    'BladeTowerClearance', ...
    'TowerTopDisp', ...
    'MSLSectionMoment'};
responseUnits = {'m','m','kN-m'};
rankingHistoryColumns = [{'CellIndex','CellCandidateCount','CellCoverage','TOPSISScore'}, ...
    strcat('Weight_',responseNames),{'Weight_Coverage'}, ...
    strcat('BaseEntropyWeight_',responseNames),{'BaseEntropyWeight_Coverage'}, ...
    strcat('LOORMS_',responseNames)];

X_v = abs(X_m).*X_cov;
nVar = numel(X_m);

clear InputOpts
for jj = 1:nVar
    InputOpts.Marginals(jj).Name = sprintf('x%d',jj);
    InputOpts.Marginals(jj).Type = 'Gaussian';
    InputOpts.Marginals(jj).Moments = [X_m(jj),X_v(jj)];
end
myInput = uq_createInput(InputOpts);

validationCaseTag = sprintf( ...
    'DLC62a_steady_var%d_resp%d_MSLMoment',nVar,N_response);
physicsTag = sprintf('Az%03d_WaveTMax%d_CurrDir%d', ...
    cfg.RotorAzimuthDeg,cfg.WaveTMax,cfg.CurrentDirectionDeg);
caseTag = sprintf('%s_%s',validationCaseTag,physicsTag);
modelRoot = fullfile(cfg.outputDir,['DLC62a_models_' physicsTag]);
if ~isfolder(modelRoot), mkdir(modelRoot); end

sampleTag = sprintf( ...
    'ini%d_add%d',SS_ini,maxn);

runTag = sprintf( ...
    'run%d',label);

outDir = fullfile(modelRoot, ...
    sprintf('topcvv_ini%d_add%d_%s_%s_response_balance', ...
    SS_ini,maxn,runTag,lower(gpOpts.KernelFunction)));

if ~exist(outDir,'dir')
    mkdir(outDir);
end

commonInitFile = fullfile(modelRoot, ...
    sprintf('common_initial_N%d_%s.mat',SS_ini,runTag));

progressFile = fullfile(outDir,'Agp_progress.mat');

resultFile = fullfile(outDir,'Agp_result.mat');

validationFile = fullfile(cfg.outputDir, ...
    ['DLC62a_validation_' physicsTag],'N1000', ...
    sprintf('ver_%s_N1000.mat',validationCaseTag));

fprintf('\nCurrent sampling configuration:\n');
fprintf('  Design load case      : DLC 6.2a / parked steady-EWM\n');
fprintf('  Operation state       : %s (parked-locked implementation)\n',cfg.OperationState);
fprintf('  Mean U / Hs / Tp      : %.6g m/s / %.6g m / %.6g s\n',X_m(1:3));
fprintf('  Mean current          : %.6g m/s\n',X_m(4));
fprintf('  Yaw misalignment    : %.6g deg\n',cfg.YawMisalignmentDeg);
fprintf('  Wind / wave direction : %.6g / %.6g deg\n', ...
    cfg.WindDirectionDeg,cfg.WaveDirectionDeg);
fprintf('  Feather pitch         : %.6g deg\n',cfg.FeatherPitchDeg);
fprintf('  Rotor state           : %s\n',cfg.RotorState);
fprintf('  Sampling method       : TOPSIS-CVV with response-error-adjusted weights and coverage\n');
fprintf('  Surrogate             : fitrgp / %s\n',gpOpts.KernelFunction);
fprintf('  Fixed normalized Sigma: %.3g (numerical only)\n',gpOpts.Sigma);
fprintf('  Initial samples       : %d\n',SS_ini);
fprintf('  Adaptive additions    : %d\n',maxn);
fprintf('  Total training samples: %d\n',SS_ini+maxn);
fprintf('  Output directory      : %s\n',outDir);
fprintf('  Progress file         : %s\n',progressFile);
fprintf('  Result file           : %s\n\n',resultFile);

physicsSignature=makePhysicsSignature(cfg,X_m,X_cov);
fprintf('DLC62a physics: Az=%g deg; TMax=%g s; WaveTMax=%g s; currentDir=%g deg.\n', ...
    cfg.RotorAzimuthDeg,cfg.TMax,cfg.WaveTMax,cfg.CurrentDirectionDeg);

[x_ini,y_ini] = obtainCommonInitialDesign( ...
    myInput,SS_ini,nVar,N_response,cfg,commonInitFile,physicsSignature);

[hasValidation,x_ver,y_ver] = loadValidationSet( ...
    validationFile,nVar,N_response,physicsSignature);

if exist(progressFile,'file')
    S = load(progressFile);
    if ~isfield(S,'physicsSignature') || ...
            ~isequaln(S.physicsSignature,physicsSignature) || ...
            ~isfield(S,'cfg') || ~isequaln(S.cfg,cfg)
        error('DLC62a:CheckpointPhysicsMismatch', ...
            'Checkpoint is from different physical settings: %s',progressFile);
    end
    if ~isfield(S,'modelBackend') || ~strcmp(S.modelBackend,modelBackend) || ...
            ~isfield(S,'gpOpts') || ~isequaln(S.gpOpts,gpOpts)
        error('FitrgpCheckpoint:SettingsMismatch', ...
            ['Checkpoint backend/settings differ from this run. Use a new label ', ...
             'or output folder; do not reuse DACE or other-kernel histories.']);
    end
    required = {'Xs','Ys','x_cand','nn','RMSEgp','RRgp','rankingHistory','rankingHistoryColumns'};
    validProgress = all(isfield(S,required)) && ...
        size(S.Xs,2) == nVar && size(S.Ys,2) == N_response && ...
        size(S.Ys,1) == size(S.Xs,1) && ...
        S.nn >= 0 && S.nn <= maxn && ...
        size(S.Xs,1) == SS_ini + S.nn && ...
        isequal(S.rankingHistoryColumns,rankingHistoryColumns) && ...
        isequal(size(S.rankingHistory),[maxn,numel(rankingHistoryColumns)]);

    if validProgress
        Xs = S.Xs;
        Ys = S.Ys;
        x_cand = S.x_cand;
        nn = S.nn;
        rankingHistory = S.rankingHistory;

        % Resize history arrays safely when maxn is changed.
        RMSEgp = nan(maxn,N_response);
        RRgp = nan(maxn,N_response);

        nOldRMSE = min([nn,size(S.RMSEgp,1),maxn]);
        nOldRR = min([nn,size(S.RRgp,1),maxn]);
        if nOldRMSE > 0
            RMSEgp(1:nOldRMSE,:) = S.RMSEgp(1:nOldRMSE,:);
        end
        if nOldRR > 0
            RRgp(1:nOldRR,:) = S.RRgp(1:nOldRR,:);
        end

        selectedCandidateIndex = nan(maxn,1);
        if isfield(S,'selectedCandidateIndex')
            nOldIndex = min([nn,numel(S.selectedCandidateIndex),maxn]);
            if nOldIndex > 0
                selectedCandidateIndex(1:nOldIndex) = ...
                    S.selectedCandidateIndex(1:nOldIndex);
            end
        end

        fprintf('Resuming adaptive enrichment at iteration %d/%d.\n',nn,maxn);
    else
        error('Progress file incompatible with seven inputs and three outputs: \n%s', ...
            progressFile);
    end
else
    Xs = x_ini;
    Ys = y_ini;

    rng(cfg.CandidateSeed,'twister');
    x_cand = uq_getSample(myInput,SS_cand,'MC');

    nn = 0;
    RMSEgp = nan(maxn,N_response);
    RRgp = nan(maxn,N_response);
    selectedCandidateIndex = nan(maxn,1);
    rankingHistory = nan(maxn,numel(rankingHistoryColumns));

    save([progressFile '.tmp.mat'],'Xs','Ys','x_cand','nn','RMSEgp','RRgp', ...
        'selectedCandidateIndex','rankingHistory','rankingHistoryColumns','X_m','X_cov','X_v', ...
        'responseNames','responseUnits','SS_ini','maxn', ...
        'caseTag','sampleTag','cfg','modelBackend','gpOpts','physicsSignature','-v7.3');
    [saveOK,saveMsg]=movefile([progressFile '.tmp.mat'],progressFile,'f');
    if ~saveOK, error('DLC62a:CheckpointWriteFailed','%s',saveMsg); end
end

while nn < maxn
    nextIter = nn+1;
    fprintf('\n===== Adaptive enrichment %d/%d =====\n',nextIter,maxn);

    [x_new,selectedCellIndex,selection] = TopCVV_responseBalance_fitrgp( ...
        Xs,Ys,x_cand,X_m,X_v,gpOpts);
    rankingRow = [selectedCellIndex,selection.CellCandidateCounts(selectedCellIndex), ...
        selection.CellCoverage(selectedCellIndex),selection.TOPSISScore(selectedCellIndex), ...
        selection.RankingWeights,selection.BaseRankingWeights,selection.ResponseNeed];
    fprintf('Selected Voronoi cell: %d, candidates: %d, coverage: %.6g, TOPSIS: %.6f\n', ...
        rankingRow(1:4));
    fprintf('Ranking weights [clearance, displacement, MSL moment, coverage]: %s\n', ...
        mat2str(selection.RankingWeights,6));
    fprintf('Coverage-weighted RMS LOO errors: %s\n',mat2str(selection.ResponseNeed,6));

    if size(x_new,1) ~= 1 || size(x_new,2) ~= nVar
        error('TopCVV_responseBalance_fitrgp must return a 1-by-%d point.',nVar);
    end

    if ~isequaln(makePhysicsSignature(cfg,X_m,X_cov),physicsSignature)
        error('DLC62a:SourcesChanged', ...
            'Source OpenFAST inputs changed since this run started.');
    end
    y_new = evaluateOpenFASTPoint( ...
        x_new,cfg,sprintf('adaptive point %d/%d',nextIter,maxn));
    if ~isequaln(makePhysicsSignature(cfg,X_m,X_cov),physicsSignature)
        error('DLC62a:SourcesChanged', ...
            'Source OpenFAST inputs changed during a high-fidelity evaluation.');
    end

    Xs(end+1,:) = x_new;
    Ys(end+1,:) = y_new;

    [isFound,idx] = ismember(x_new,x_cand,'rows');
    if isFound
        selectedCandidateIndex(nextIter) = idx;
        x_cand(idx,:) = [];
    else
        warning('Selected point missing from the candidate pool.');
    end

    nn = nextIter;
    rankingHistory(nn,:) = rankingRow;

    if hasValidation
        [RMSEgp(nn,:),RRgp(nn,:)] = validationMetrics( ...
            Xs,Ys,x_ver,y_ver,gpOpts);
        fprintf('NRMSE: %s\n',mat2str(RMSEgp(nn,:),5));
        fprintf('R2 (%%): %s\n',mat2str(RRgp(nn,:),5));
    end

    save([progressFile '.tmp.mat'],'Xs','Ys','x_cand','nn','RMSEgp','RRgp', ...
        'selectedCandidateIndex','rankingHistory','rankingHistoryColumns','X_m','X_cov','X_v', ...
        'responseNames','responseUnits','SS_ini','maxn', ...
        'caseTag','sampleTag','cfg','modelBackend','gpOpts','physicsSignature','-v7.3');
    [saveOK,saveMsg]=movefile([progressFile '.tmp.mat'],progressFile,'f');
    if ~saveOK, error('DLC62a:CheckpointWriteFailed','%s',saveMsg); end
end

% Rebuild missing RMSE/R2 histories after the N1000 reference finishes.
% This never runs OpenFAST; it only refits the GP to past train prefixes.
if hasValidation && nn>0 && ...
        (any(~isfinite(RMSEgp(1:nn,:)),'all') || ...
         any(~isfinite(RRgp(1:nn,:)),'all'))
    [RMSEgp,RRgp,nFilled]=fillMissingValidationHistory( ...
        RMSEgp,RRgp,Xs,Ys,SS_ini,nn,x_ver,y_ver,gpOpts);
    if nFilled>0
        fprintf('Backfilled %d historical metric rows.\n',nFilled);
        save([progressFile '.tmp.mat'],'Xs','Ys','x_cand','nn','RMSEgp','RRgp', ...
            'selectedCandidateIndex','rankingHistory','rankingHistoryColumns','X_m','X_cov','X_v', ...
            'responseNames','responseUnits','SS_ini','maxn', ...
            'caseTag','sampleTag','cfg','modelBackend','gpOpts','physicsSignature','-v7.3');
        [saveOK,saveMsg]=movefile([progressFile '.tmp.mat'],progressFile,'f');
        if ~saveOK, error('DLC62a:CheckpointWriteFailed','%s',saveMsg); end
    end
end

[~,~,dmodels] = validationMetrics( ...
    Xs,Ys, ...
    chooseValidationX(hasValidation,x_ver,Xs), ...
    chooseValidationY(hasValidation,y_ver,Ys),gpOpts);

% dmodels is retained as a variable-name alias for older loaders only.
% Its elements are fitrgp WRAPPERS, not DACE models; use the provided predictor.
gpmodels = dmodels;
trainMaxAbsError = cellfun(@(m) m.trainMaxAbsError,gpmodels);
trainMaxAbsErrorStandardized = cellfun( ...
    @(m) m.trainMaxAbsErrorStandardized,gpmodels);
fprintf('Training maximum absolute errors (original units): %s\n', ...
    mat2str(trainMaxAbsError,6));
fprintf('Training maximum absolute errors (standardized): %s\n', ...
    mat2str(trainMaxAbsErrorStandardized,6));
if any(trainMaxAbsErrorStandardized > 1e-3)
    warning('FitrgpTraining:InterpolationCheck', ...
        ['Training residual exceeds 1e-3 in standardized units. Inspect ', ...
         'conditioning and fit settings; exact interpolation is not guaranteed.']);
end
sampleMethod = 'TopCVV adaptive enrichment (fitrgp, error-adjusted entropy TOPSIS with MC coverage)';
save(resultFile,'Xs','Ys','x_ini','y_ini','x_cand', ...
    'RMSEgp','RRgp','dmodels','selectedCandidateIndex','rankingHistory','rankingHistoryColumns', ...
    'X_m','X_cov','X_v','responseNames','responseUnits', ...
    'SS_ini','maxn','caseTag','sampleTag', ...
    'sampleMethod','cfg','modelBackend','gpOpts','gpmodels', ...
    'trainMaxAbsError','trainMaxAbsErrorStandardized','physicsSignature','-v7.3');

fprintf('\nAdaptive sampling completed. Result saved to:\n%s\n',resultFile);
end

function X = chooseValidationX(hasValidation,x_ver,Xs)
    if hasValidation
        X = x_ver;
    else
        X = Xs;
    end
end

function Y = chooseValidationY(hasValidation,y_ver,Ys)
    if hasValidation
        Y = y_ver;
    else
        Y = Ys;
    end
end

function [NRMSE,R2Percent,dmodels] = validationMetrics( ...
    Xs,Ys,x_ver,y_ver,gpOpts)
% Fit one noise-free-configured fitrgp model per response; original metrics unchanged.
    nResponse = size(Ys,2);
    NRMSE = nan(1,nResponse);

    R2Percent = nan(1,nResponse);
    dmodels = cell(1,nResponse);

    for rr = 1:nResponse
        dmodels{rr} = fitFitrgpNoiseless(Xs,Ys(:,rr),gpOpts);
        yPred = predictFitrgpNoiseless(x_ver,dmodels{rr});
        yPred = yPred(:);

        residual = y_ver(:,rr)-yPred;
        responseRange = max(y_ver(:,rr))-min(y_ver(:,rr));
        if responseRange <= eps
            responseRange = 1;
        end

        NRMSE(rr) = sqrt(mean(residual.^2))/responseRange;

        SST = sum((y_ver(:,rr)-mean(y_ver(:,rr))).^2);
        if SST > eps
            R2Percent(rr) = 100*(1-sum(residual.^2)/SST);
        end
    end
end

function [x_ini,y_ini] = obtainCommonInitialDesign( ...
    myInput,SS_ini,nVar,nResponse,cfg,commonInitFile,physicsSignature)
% Cache the ten initial high-fidelity evaluations for restart.
% An atomic Java directory creation protects this shared MAT from simultaneous
% independent MATLAB sessions. Stop the other session before deleting a stale lock.
    rng(cfg.InitialSeed,'twister');
    xReference = uq_getSample(myInput,SS_ini,'LHS');
    lockDir = [commonInitFile '.lock'];
    if ~usejava('jvm')
        error('DLC62a:JavaRequired', ...
            'Shared-initial lock needs MATLAB JVM. Run from desktop MATLAB.');
    end
    lockObject = javaObject('java.io.File',lockDir);
    lockTimer = tic;
    while ~logical(lockObject.mkdir())
        if toc(lockTimer)>43200
            error('DLC62a:InitLockTimeout', ...
                ['The common-initial lock is still present after 12 hours: %s\n', ...
                 'Check that no other MATLAB job owns it before removing it.'],lockDir);
        end
        if toc(lockTimer)>10
            fprintf('Waiting for shared initial sample evaluation: %s\n',commonInitFile);
        end
        pause(5);
    end
    lockCleanup=onCleanup(@() releaseCommonInitLock(lockDir));

    x_ini=xReference;
    y_ini=nan(SS_ini,nResponse);
    if isfile(commonInitFile)
        S=load(commonInitFile);
        if ~isfield(S,'physicsSignature') || ...
                ~isequaln(S.physicsSignature,physicsSignature) || ...
                ~all(isfield(S,{'x_ini','y_ini'})) || ...
                ~isequal(size(S.x_ini),[SS_ini,nVar]) || ...
                ~isequal(size(S.y_ini),[SS_ini,nResponse]) || ...
                max(abs(S.x_ini(:)-xReference(:)))>=1e-10
            error('DLC62a:CommonInitialMismatch', ...
                'Common initial file has incompatible physics or samples: %s',commonInitFile);
        end
        x_ini=S.x_ini;
        y_ini=S.y_ini;
        fprintf('Shared initial design loaded: %d/%d HF points.\n', ...
            nnz(all(isfinite(y_ini),2)),SS_ini);
    end
    for ii=1:SS_ini
        if all(isfinite(y_ini(ii,:)))
            continue;
        end
        if ~isequaln(makePhysicsSignature(cfg,physicsSignature.X_m, ...
                physicsSignature.X_cov),physicsSignature)
            error('DLC62a:SourcesChanged','Base inputs changed during initial sampling.');
        end
        y_ini(ii,:)=evaluateOpenFASTPoint( ...
            x_ini(ii,:),cfg,sprintf('common initial point %d/%d',ii,SS_ini));
        if ~isequaln(makePhysicsSignature(cfg,physicsSignature.X_m, ...
                physicsSignature.X_cov),physicsSignature)
            error('DLC62a:SourcesChanged','Base inputs changed during initial simulation.');
        end
        if ~all(isfinite(y_ini(ii,:)))
            error('DLC62a:BadInitialOutput','Nonfinite response at initial point %d.',ii);
        end
        tempFile=[commonInitFile '.tmp.mat'];
        save(tempFile,'x_ini','y_ini','physicsSignature','-v7.3');
        [ok,msg]=movefile(tempFile,commonInitFile,'f');
        if ~ok
            error('DLC62a:InitSaveFailed','%s',msg);
        end
        fprintf('Shared initial point %d/%d complete.\n',ii,SS_ini);
    end
    clear lockCleanup;
end

function releaseCommonInitLock(lockDir)
    if isfolder(lockDir)
        [ok,msg]=rmdir(lockDir);
        if ~ok
            warning('DLC62a:LockRelease','Failed to remove %s: %s',lockDir,msg);
        end
    end
end

function [hasValidation,x_ver,y_ver] = loadValidationSet( ...
    validationFile,nVar,nResponse,physicsSignature)
% Validation can be missing while the 1000-point parallel job is still running.
% Never use a legacy or physically incompatible validation set.
    hasValidation=false;
    x_ver=[];
    y_ver=[];
    if ~isfile(validationFile)
        warning('DLC62a:ValidationPending', ...
            ['The Az60 N1000 reference is not yet complete: %s\n', ...
             'Training may run; NRMSE/R2 will be NaN until the reference is done.'], ...
             validationFile);
        return;
    end
    S=load(validationFile,'x_ver','y_ver','physicsSignature');
    if ~isfield(S,'physicsSignature') || ...
            ~isequaln(S.physicsSignature,physicsSignature)
        error('DLC62a:ValidationPhysicsMismatch', ...
            ['The independent N1000 validation set was generated with ', ...
             'different OpenFAST source/settings. Do not mix datasets: %s'], ...
             validationFile);
    end
    if ~isfield(S,'x_ver') || ~isfield(S,'y_ver') || ...
            size(S.x_ver,1)~=1000 || size(S.x_ver,2)~=nVar || size(S.y_ver,2)<nResponse || ...
            size(S.x_ver,1)~=size(S.y_ver,1) || ...
            any(~isfinite(S.x_ver(:))) || ...
            any(~isfinite(S.y_ver(:,1:nResponse)),'all')
        error('DLC62a:IncompleteValidation', ...
            'Incomplete/invalid final N1000 validation set: %s',validationFile);
    end
    x_ver=S.x_ver;
    y_ver=S.y_ver(:,1:nResponse);
    hasValidation=true;
    fprintf('Verified %d N1000 validation points and matching physics signature.\n', ...
        size(x_ver,1));
end

function [RMSEgp,RRgp,nFilled] = fillMissingValidationHistory( ...
    RMSEgp,RRgp,Xs,Ys,SS_ini,nn,x_ver,y_ver,gpOpts)
% Rebuild old NaN metric rows without running OpenFAST again.
    nFilled=0;
    for k=1:nn
        if all(isfinite(RMSEgp(k,:))) && all(isfinite(RRgp(k,:)))
            continue;
        end
        m=SS_ini+k;
        [RMSEgp(k,:),RRgp(k,:)]=validationMetrics( ...
            Xs(1:m,:),Ys(1:m,:),x_ver,y_ver,gpOpts);
        nFilled=nFilled+1;
        fprintf('Backfilled validation k=%d/%d, R2(%%)=%s\n', ...
            k,nn,mat2str(RRgp(k,:),4));
    end
end
