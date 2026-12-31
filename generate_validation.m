function resultFile = validate_dlc62a(useParallel)
%VALIDATE_DLC62A Generate 1,000 independent validation cases and checkpoint each chunk.
% Pass true for four local workers, or omit the argument to run serially.
% An incomplete run returns an empty path. Run again to retry pending points.
if nargin < 1, useParallel = false; end
validateattributes(useParallel,{'logical'},{'scalar'});
[cfg,X_m,X_cov] = dlc62a_config();
oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng));
if exist('uqlab','file') ~= 2
    error('UQLab not found on MATLAB path.');
end
uqlab;
rng(0,'twister');

%% ========================= Easy-to-edit settings ===========================
SS_ver          = 1000;
N_response      = 3;
nWorkers        = 4;       % Recommend <= 4 initially due to OpenFAST I/O and memory.
chunkSize       = 20;      % Checkpoint after each chunk (not once after all runs).
maxChunksPerRun = Inf;     % For a smoke test, set to 1, then change back to Inf.

X_v   = abs(X_m).*X_cov;
nVar  = numel(X_m);

DLCName = 'DLC6.2a';
OperationState = 'Parked-locked (steady wind simplification)';
RotorState = 'Parked-locked';
responseNames = {'BladeTowerClearance','TowerTopDisp','MSLSectionMoment'};
responseUnits = {'m','m','kN-m'};
% Output is tagged: avoids accidentally accepting old physics checkpoint/results.
caseTag = sprintf('DLC62a_steady_var%d_resp%d_MSLMoment',nVar,N_response);
physicsTag = sprintf('Az%03d_WaveTMax%d_CurrDir%d', ...
    cfg.RotorAzimuthDeg,cfg.WaveTMax,cfg.CurrentDirectionDeg);
outDir = fullfile(cfg.outputDir,['DLC62a_validation_' physicsTag],sprintf('N%d',SS_ver));
if ~exist(outDir,'dir'), mkdir(outDir); end
progressFile = fullfile(outDir,sprintf('ver_%s_N%d_progress.mat',caseTag,SS_ver));
resultFile = fullfile(outDir,sprintf('ver_%s_N%d.mat',caseTag,SS_ver));

% A strict snapshot prevents resuming a partial dataset after source files or
% sampling/statistical settings have been modified. Source stamps are recorded
% BEFORE parallel workers run; the master checks stamps each new chunk.
physicsSignature = makePhysicsSignature(cfg,X_m,X_cov);

fprintf('\n===== DLC 6.2a validation / N=%d =====\n',SS_ver);
fprintf('4 env + 3 structural inputs, independent Gaussian; LHS sample design.\n');
fprintf('WindType=1; Azimuth=%g; yaw=%g; wave TMax=%g; Time=[%g,%g]s\n', ...
    cfg.RotorAzimuthDeg,cfg.YawMisalignmentDeg,cfg.WaveTMax, ...
    cfg.TStartSteady,cfg.TMax);
fprintf('Output: %s\n',resultFile);

%% ====================== Restore or generate LHS samples ======================
if isfile(resultFile)
    Q = load(resultFile,'x_ver','y_ver','physicsSignature');
    if ~isfield(Q,'physicsSignature') || ...
            ~isequaln(Q.physicsSignature,physicsSignature)
        error('Existing FINAL data has different physical settings: %s',resultFile);
    end
    if isequal(size(Q.x_ver),[SS_ver,nVar]) && ...
       isequal(size(Q.y_ver),[SS_ver,N_response]) && ...
       all(isfinite(Q.x_ver(:))) && all(isfinite(Q.y_ver(:)))
        fprintf('Completed N=%d data already exists. Nothing to rerun.\n',SS_ver);
        return;
    end
    error('Final MAT exists but incomplete: %s',resultFile);
elseif isfile(progressFile)
    Q = load(progressFile);
    if ~isfield(Q,'physicsSignature') || ...
       ~isequaln(Q.physicsSignature,physicsSignature)
        error(['Checkpoint configuration/source inputs changed; cannot safely ', ...
               'resume these runs. Archive the old folder first: %s'],outDir);
    end
    if ~isfield(Q,'SS_ver') || Q.SS_ver~=SS_ver || ...
       ~isequal(size(Q.x_ver),[SS_ver,nVar]) || ...
       ~isequal(size(Q.y_ver),[SS_ver,N_response]) || ...
       any(~isfinite(Q.x_ver(:)))
        error('Malformed progress checkpoint: %s',progressFile);
    end
    x_ver = Q.x_ver;
    y_ver = Q.y_ver;
    if isfield(Q,'failureMessages') && numel(Q.failureMessages)==SS_ver
        failureMessages = Q.failureMessages;
    else
        failureMessages = cell(SS_ver,1);
    end
    completedMask = all(isfinite(y_ver),2);
    fprintf('Recovered %d/%d completed points.\n',nnz(completedMask),SS_ver);
else
    clear InputOpts
    for j=1:nVar
        InputOpts.Marginals(j).Name=sprintf('x%d',j);
        InputOpts.Marginals(j).Type='Gaussian';
        InputOpts.Marginals(j).Moments=[X_m(j),X_v(j)];
    end
    myInput=uq_createInput(InputOpts);
    x_ver=uq_getSample(myInput,SS_ver,'LHS');
    y_ver=nan(SS_ver,N_response);
    completedMask=false(SS_ver,1);
    failureMessages=cell(SS_ver,1);
    checkpoint=makeCheckpoint(x_ver,y_ver,completedMask,failureMessages, ...
        physicsSignature,SS_ver,N_response,X_m,X_cov,X_v, ...
        responseNames,responseUnits,caseTag,DLCName,OperationState, ...
        RotorState,cfg);
    saveCheckpoint(progressFile,checkpoint);
    fprintf('Saved NEW fixed LHS design with %d inputs.\n',SS_ver);
end

%% ===================== Run independent OpenFAST cases ========================
if useParallel
    pool=gcp('nocreate');
    if isempty(pool)
        parpool('local',nWorkers);
    elseif pool.NumWorkers~=nWorkers
        fprintf('Existing parallel pool has %d workers; using it.\n',pool.NumWorkers);
    end
end

pending=find(~completedMask);
nChunks=ceil(numel(pending)/chunkSize);
nChunks=min(nChunks,maxChunksPerRun);
if isempty(pending), fprintf('No pending cases.\n'); end

for c=1:nChunks
    currentSignature=makePhysicsSignature(cfg,X_m,X_cov);
    if ~isequaln(physicsSignature,currentSignature)
        error('Base OpenFAST input files changed during run; stopped to protect the dataset.');
    end
    first=(c-1)*chunkSize+1;
    ids=pending(first:min(first+chunkSize-1,numel(pending)));
    yBatch=nan(numel(ids),N_response);
    errBatch=cell(numel(ids),1);

    if useParallel
        parfor q=1:numel(ids)
            id=ids(q);
            try
                % Prevent OpenFAST DLL/BLAS/OpenMP oversubscription per worker.
                setenv('OMP_NUM_THREADS','1');
                yi=evaluateOpenFASTPoint(x_ver(id,:),cfg,sprintf('validation point %d',id));
                if all(isfinite(yi))
                    yBatch(q,:)=yi;
                else
                    errBatch{q}='OpenFAST response has NaN/Inf';
                end
            catch ME
                errBatch{q}=sprintf('%s: %s',ME.identifier,ME.message);
            end
        end
    else
        for q=1:numel(ids)
            id=ids(q);
            try
                yi=evaluateOpenFASTPoint(x_ver(id,:),cfg,sprintf('validation point %d',id));
                if all(isfinite(yi))
                    yBatch(q,:)=yi;
                else
                    errBatch{q}='OpenFAST response has NaN/Inf';
                end
            catch ME
                errBatch{q}=sprintf('%s: %s',ME.identifier,ME.message);
            end
        end
    end

    ok=all(isfinite(yBatch),2);
    y_ver(ids(ok),:)=yBatch(ok,:);
    for q=1:numel(ids)
        if ok(q)
            failureMessages{ids(q)}='';
        else
            failureMessages{ids(q)}=errBatch{q};
            fprintf(2,'FAILED case %d: %s\n',ids(q),errBatch{q});
        end
    end
    completedMask=all(isfinite(y_ver),2);
    checkpoint=makeCheckpoint(x_ver,y_ver,completedMask,failureMessages, ...
        physicsSignature,SS_ver,N_response,X_m,X_cov,X_v, ...
        responseNames,responseUnits,caseTag,DLCName,OperationState, ...
        RotorState,cfg);
    saveCheckpoint(progressFile,checkpoint);
    fprintf('Chunk %d/%d: %d/%d done, %d failures.\n', ...
        c,nChunks,nnz(completedMask),SS_ver,nnz(~ok));
    if ~any(ok)
        warning('All OpenFAST cases in this chunk failed; stopped for troubleshooting.');
        break;
    end
end

%% =========================== Save final result ==============================
completedMask=all(isfinite(y_ver),2);
if all(completedMask)
    save(resultFile,'x_ver','y_ver','completedMask','physicsSignature', ...
        'SS_ver','N_response','X_m','X_cov','X_v', ...
        'responseNames','responseUnits','caseTag', ...
        'DLCName','OperationState','RotorState','cfg','-v7.3');
    fprintf('\nAll %d samples completed: %s\n',SS_ver,resultFile);
else
    fprintf('\nProgress %d/%d; rerun the SAME program to continue.\n', ...
        nnz(completedMask),SS_ver);
    fprintf('Checkpoint: %s\n',progressFile);
    resultFile = '';
end
end

function checkpoint=makeCheckpoint(x_ver,y_ver,completedMask,failureMessages, ...
    physicsSignature,SS_ver,N_response,X_m,X_cov,X_v, ...
    responseNames,responseUnits,caseTag,DLCName,OperationState, ...
    RotorState,cfg)
    checkpoint=struct('x_ver',x_ver,'y_ver',y_ver, ...
        'completedMask',completedMask,'failureMessages',{failureMessages}, ...
        'physicsSignature',physicsSignature, ...
        'SS_ver',SS_ver,'N_response',N_response, ...
        'X_m',X_m,'X_cov',X_cov,'X_v',X_v, ...
        'responseNames',{responseNames},'responseUnits',{responseUnits}, ...
        'caseTag',caseTag,'DLCName',DLCName, ...
        'OperationState',OperationState,'RotorState',RotorState,'cfg',cfg);
end

function saveCheckpoint(progressFile,checkpoint)
    % Atomic progress-file replacement to reduce damage from interruptions.
    tempFile=[progressFile,'.tmp.mat'];
    save(tempFile,'-struct','checkpoint','-v7.3');
    [ok,msg]=movefile(tempFile,progressFile,'f');
    if ~ok, error('DLC62a:CheckpointWriteFailed','%s',msg); end
end
