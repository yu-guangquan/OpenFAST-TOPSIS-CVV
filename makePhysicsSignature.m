function signature=makePhysicsSignature(cfg,X_m,X_cov)
baseCaseDir=fileparts(cfg.baseFASTfile);
sourceAeroFile=resolveOFPath(baseCaseDir,getOFToken(cfg.baseFASTfile,'AeroFile'));
if ~isfile(sourceAeroFile)
    error('OpenFASTCVV:MissingAeroDyn','Missing source AeroDyn: %s',sourceAeroFile);
end
wakeVal=str2double(getOFToken(sourceAeroFile,'Wake_Mod'));
uaVal=str2double(getOFToken(sourceAeroFile,'UA_Mod'));
twrVal=getOFToken(sourceAeroFile,'TwrAero');
if wakeVal~=0 || uaVal~=0 || ~strcmpi(twrVal,'True')
    error('OpenFASTCVV:ParkedAeroDynMismatch', ...
        ['AeroDyn must match N1000 parked configuration: ', ...
         'Wake_Mod=0, UA_Mod=0, TwrAero=True. Found %g, %g, %s in %s'], ...
        wakeVal,uaVal,twrVal,sourceAeroFile);
end
if ~strcmpi(getOFToken(sourceAeroFile,'AoA34'),'False')
    error('OpenFASTCVV:AoA34','Use AoA34=False for the parked AeroDyn template.');
end
    % Source files' sizes/dates + all meaningful fixed physical settings.
    base=cfg.baseFASTfile;
    baseDir=fileparts(base);
    [parentDir,~,~]=fileparts(baseDir);
    directNames={'EDFile','AeroFile','ServoFile','SeaStFile', ...
                 'HydroFile','SubFile'};
    paths=[{cfg.FASTexe,base},cell(1,numel(directNames)+1)];
    for k=1:numel(directNames)
        paths{k+2}=resolveOFPath(baseDir,getOFToken(base,directNames{k}));
    end
    paths{end}=fullfile(parentDir,'5MW_Baseline', ...
        'NRELOffshrBsline5MW_InflowWind_12mps.dat');
    stamps=cell(numel(paths),1);
    for k=1:numel(paths)
        if ~isfile(paths{k})
            error('Required OpenFAST source file missing: %s',paths{k});
        end
        info=dir(paths{k});
        stamps{k}=sprintf('%s|%d|%.12f',paths{k},info.bytes,info.datenum);
    end
    signature=struct( ...
        'Version',3,'Sources',{stamps},'X_m',X_m,'X_cov',X_cov, ...
        'TStartSteady',cfg.TStartSteady,'TMax',cfg.TMax, ...
        'WaveTMax',cfg.WaveTMax,'WindDir',cfg.WindDirectionDeg, ...
        'WaveDir',cfg.WaveDirectionDeg,'CurrentDir',cfg.CurrentDirectionDeg, ...
        'Yaw',cfg.YawMisalignmentDeg,'Azimuth',cfg.RotorAzimuthDeg, ...
        'Feather',cfg.FeatherPitchDeg,'ClearanceOutput',cfg.ClearanceOutput, ...
        'StrictParkedAeroDyn',cfg.StrictParkedAeroDyn);
end

function token = getOFToken(fileName,labelName)
% Read the scalar/quoted token before an exact OpenFAST parameter label.
    lines = splitlines(string(fileread(fileName)));
    pattern = ['^\s*("[^"]*"|\S+)\s+', ...
        regexptranslate('escape',labelName),'(?:\s|-|$)'];
    for ii = 1:numel(lines)
        parts = regexp(char(lines(ii)),pattern,'tokens','once');
        if isempty(parts)
            continue;
        end
        token = strtrim(parts{1});
        if startsWith(token,'"') && endsWith(token,'"')
            token = token(2:end-1);
        end
        return;
    end
    error('OpenFASTCVV:MissingOFParameter', ...
        'Parameter %s was not found in:\n%s',labelName,fileName);
end

function filePath = resolveOFPath(parentDir,fileToken)
% Keep absolute Windows/UNC/POSIX paths; resolve other tokens at parentDir.
    fileToken = char(fileToken);
    if isempty(fileToken)
        error('OpenFASTCVV:EmptyFileReference','Empty OpenFAST file reference.');
    end
    isAbsolute = ~isempty(regexp(fileToken, ...
        '^(?:[A-Za-z]:[\\/]|[\\/]{2}|/)','once'));
    if isAbsolute
        filePath = fileToken;
    else
        filePath = fullfile(parentDir,fileToken);
    end
end
