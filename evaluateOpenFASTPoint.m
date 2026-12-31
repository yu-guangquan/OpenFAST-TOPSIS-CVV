function y = evaluateOpenFASTPoint(x, cfg, sampleLabel)
% Run one steady-wind OpenFAST realization and extract three responses:
%   y(1): minimum ElastoDyn blade-tip distance to the yaw axis / m
%   y(2): maximum tower-top horizontal displacement / m
%   y(3): maximum resultant MSL-section bending moment / kN-m

    validateattributes(x, {'numeric'}, {'row','numel',7,'finite','real'});

    x1 = x(1);          % mean wind speed / m/s
    x2 = x(2);          % significant wave height / m
    x3 = x(3);          % peak spectral period / s
    x4 = x(4);          % surface current speed / m/s
    E  = x(5)*1e11;     % Young's modulus / Pa
    rho = x(6)*1e3;     % material density / kg/m3
    t   = x(7);         % monopile wall thickness / m
    nu  = 0.30;
    G   = E/(2*(1+nu));

    [baseCaseDir, baseName, ~] = fileparts(cfg.baseFASTfile);
    % A unique sibling directory preserves relative paths to 5MW_Baseline.
    % Only this fresh copy is removed, and only after successful extraction.
    parentDir = fileparts(baseCaseDir);
    newCaseDir = tempname(parentDir);
    [ok,msg,msgID] = mkdir(newCaseDir);
    if ~ok || ~isempty(msgID)
        error('OpenFASTCVV:Workspace','Cannot create a fresh case folder: %s',msg);
    end
    [ok,msg] = copyfile(baseCaseDir,newCaseDir);
    if ~ok
        error('Cannot copy the OpenFAST case: %s',msg);
    end

    FASTfile = fullfile(newCaseDir,[baseName '.fst']);
    setOFValue(FASTfile,'TMax',cfg.TMax);

    % ----- steady wind: WindType = 1 -----
    baselineDir = fullfile(parentDir,'5MW_Baseline');
    oldInflowFile = fullfile(baselineDir, ...
        'NRELOffshrBsline5MW_InflowWind_12mps.dat');
    newInflowFile = fullfile(newCaseDir,'InflowWind_x1.dat');

    if ~exist(oldInflowFile,'file')
        error('Missing InflowWind baseline file: \n%s',oldInflowFile);
    end

    copyfile(oldInflowFile,newInflowFile);
    setOFValue(FASTfile,'InflowFile','InflowWind_x1.dat');
    setOFValue(newInflowFile,'WindType',1);
    setOFValue(newInflowFile,'HWindSpeed',x1);
    setOFValue(newInflowFile,'PropagationDir',cfg.WindDirectionDeg);
    setOFValue(newInflowFile,'RefHt',90);
    setOFValue(newInflowFile,'PLExp',0.2);

    % ----- irregular waves and current -----
    seaFile = fullfile(newCaseDir,'SeaState.dat');
    setOFValue(seaFile,'WaveMod',2);
    setOFValue(seaFile,'WaveHs',x2);
    setOFValue(seaFile,'WaveTp',x3);
    setOFValue(seaFile,'WaveTMax',cfg.WaveTMax);
    setOFValue(seaFile,'WaveDir',cfg.WaveDirectionDeg);
    setOFValue(seaFile,'CurrMod',1);
    setOFValue(seaFile,'CurrSSV0',x4);
    setOFValue(seaFile,'CurrNSV0',0);
    setOFValue(seaFile,'CurrDIV',0);
    setOFValue(seaFile,'CurrSSDir',cfg.CurrentDirectionDeg);

    % ----- Parked and locked operating state -----
    % Match the validation program exactly:
    %   yaw misalignment = 90 deg, rotor speed = 0 rpm,
    %   GenDOF/DrTrDOF/YawDOF disabled, all blades feathered to 90 deg,
    %   pitch/torque/active-yaw control disabled.
    edFile = localizeOFModuleFile(FASTfile,'EDFile','ElastoDyn_local.dat', ...
        {'BldFile(1)','BldFile(2)','BldFile(3)','TwrFile','FurlFile'});
    servoFile = localizeOFModuleFile(FASTfile,'ServoFile','ServoDyn_local.dat', ...
        {'DLL_FileName','DLL_InFile','BStCfiles','NStCfiles', ...
         'TStCfiles','SStCfiles'});

    % Fixed 90-deg yaw misalignment.
    setOFValue(edFile,'NacYaw',cfg.YawMisalignmentDeg);
    setOFValue(edFile,'YawDOF',false);
    setOFValue(servoFile,'YawNeut',cfg.YawMisalignmentDeg);
    setOFValue(servoFile,'YCMode',0);
    setOFValue(servoFile,'NacYawF',cfg.YawMisalignmentDeg);

    % Parked-locked rotor and 90-deg feather pitch.
    setOFValue(edFile,'RotSpeed',0);
    setOFValue(edFile,'Azimuth',cfg.RotorAzimuthDeg);
    setOFValue(edFile,'GenDOF',false);
    setOFValue(edFile,'DrTrDOF',false);
    setOFValue(edFile,'BlPitch(1)',cfg.FeatherPitchDeg);
    setOFValue(edFile,'BlPitch(2)',cfg.FeatherPitchDeg);
    setOFValue(edFile,'BlPitch(3)',cfg.FeatherPitchDeg);

    % Disable power-production controls.
    setOFValue(servoFile,'PCMode',0);
    setOFValue(servoFile,'VSContrl',0);

    % Prevent manual yaw action during the simulation.
    tMax = str2double(getOFToken(FASTfile,'TMax'));
    if ~isfinite(tMax) || tMax <= 0
        error('OpenFASTCVV:InvalidTMax','Invalid TMax in %s.',FASTfile);
    end
    setOFValue(servoFile,'TYawManS',max(9999,tMax+100));

    % ----- SubDyn material and wall thickness -----
    subFile = fullfile(newCaseDir, ...
        'NRELOffshrBsline5MW_OC3Monopile_SubDyn.dat');

    verifySubDynOutputChannels(subFile, ...
        {'M2N1MKxe','M2N1MKye'});
    setSubDynCylProp(subFile,1,E,G,rho,t);

    outbFile = fullfile(newCaseDir,[baseName '.outb']);
    outFile  = fullfile(newCaseDir,[baseName '.out']);
    % Discard any outputs inherited from the template copy.
    if isfile(outbFile), delete(outbFile); end
    if isfile(outFile), delete(outFile); end
    fprintf('OpenFAST working copy: %s\n',newCaseDir);
    % ----- execute OpenFAST -----
    fprintf('\nRunning %s\n',sampleLabel);
    status = runFAST({FASTfile},cfg.FASTexe);
    if status ~= 0
        error('OpenFAST returned status %d in folder: \n%s', ...
            status,newCaseDir);
    end

    % ----- read OpenFAST output -----
    if exist(outbFile,'file')
        [Channels,ChanName,ChanUnit] = ReadFASTbinary(outbFile);
    elseif exist(outFile,'file')
        [Channels,ChanName,ChanUnit] = ReadFASTtext(outFile);
    else
        error('OpenFAST did not write an output file in: \n%s',newCaseDir);
    end

    ChanName = normalizeChannelList(ChanName);
    ChanUnit = normalizeChannelList(ChanUnit);
    [Channels,~] = keepSteadyChannels( ...
        Channels,ChanName,cfg.TStartSteady,cfg.TMax);

    % response 1: minimum ElastoDyn blade-tip distance to the yaw axis
    i1 = requireChannel(ChanName,'TipClrnc1');
    i2 = requireChannel(ChanName,'TipClrnc2');
    i3 = requireChannel(ChanName,'TipClrnc3');
    clearanceTime = min(Channels(:,[i1 i2 i3]),[],2);
    clearanceMin = min(clearanceTime);

    % response 2: maximum horizontal tower-top displacement
    ix = requireChannel(ChanName,'YawBrTDxt');
    iy = requireChannel(ChanName,'YawBrTDyt');
    towerTopDispMax = max(hypot(Channels(:,ix),Channels(:,iy)));

    % response 3: maximum resultant bending moment at z = 0 m (MSL)
    imx = requireChannel(ChanName,'M2N1MKxe');
    imy = requireChannel(ChanName,'M2N1MKye');
    Mx_kNm = convertMomentToKNm( ...
        Channels(:,imx),ChanUnit{imx},'M2N1MKxe');
    My_kNm = convertMomentToKNm( ...
        Channels(:,imy),ChanUnit{imy},'M2N1MKye');
    MSLMomentMax = max(hypot(Mx_kNm,My_kNm));

    y = [clearanceMin,towerTopDispMax,MSLMomentMax];
    if any(~isfinite(y))
        error('OpenFASTCVV:Output','Nonfinite OpenFAST output in %s',newCaseDir);
    end

    fprintf(['%s completed: clearance = %.6g m; tower-top displacement = ', ...
        '%.6g m; MSL moment = %.6g kN-m\n'], ...
        sampleLabel,y(1),y(2),y(3));

    if cfg.DeleteCaseAfterSuccess && exist(newCaseDir,'dir')
        rmdir(newCaseDir,'s');
    end
end

function list = normalizeChannelList(list)
    if ischar(list)
        list = cellstr(list);
    elseif isstring(list)
        list = cellstr(list);
    end
    list = strtrim(list);
end

function idx = requireChannel(ChanName,targetName)
    idx = find(strcmpi(strtrim(ChanName),targetName),1);
    if isempty(idx)
        error(['Missing OpenFAST output channel %s.\n', ...
            'Check the module output list.'],targetName);
    end
end

function moment_kNm = convertMomentToKNm(momentValue,unitText,channelName)
    unitNorm = lower(char(string(unitText)));
    unitNorm = strrep(unitNorm,'(','');
    unitNorm = strrep(unitNorm,')','');
    unitNorm = strrep(unitNorm,' ','');
    unitNorm = strrep(unitNorm,'·','-');
    unitNorm = strrep(unitNorm,'*','-');

    if contains(unitNorm,'mn-m') || contains(unitNorm,'mnm')
        moment_kNm = momentValue*1e3;
    elseif contains(unitNorm,'kn-m') || contains(unitNorm,'knm')
        moment_kNm = momentValue;
    elseif contains(unitNorm,'n-m') || strcmp(unitNorm,'nm')
        moment_kNm = momentValue/1e3;
    else
        warning('Unrecognized units for %s ("%s"). Assuming kN-m.', ...
            channelName,unitText);
        moment_kNm = momentValue;
    end
end

function verifySubDynOutputChannels(subFile,requiredChannels)
    if ~exist(subFile,'file')
        error('Missing SubDyn file: \n%s',subFile);
    end

    txt = fileread(subFile);
    for jj = 1:numel(requiredChannels)
        if ~contains(txt,requiredChannels{jj},'IgnoreCase',true)
            error(['Missing SubDyn channel %s.\n', ...
                'Add the channel before END in SSOutList: \n%s'], ...
                requiredChannels{jj},subFile);
        end
    end
end

function [ChannelsSteady,timeSteady] = keepSteadyChannels( ...
    Channels,ChanName,TStartSteady,TEndSteady)
    idxTime=find(strcmpi(ChanName,'Time'),1);
    if isempty(idxTime)
        error('OpenFASTCVV:MissingTime','Time output channel is missing.');
    end
    timeAll=Channels(:,idxTime);
    if max(timeAll)<TEndSteady-1e-6
        error('OpenFASTCVV:ShortOutput', ...
            'Output ends at %.4f s, expected %.4f s.',max(timeAll),TEndSteady);
    end
    keep=timeAll>=TStartSteady-1e-8 & timeAll<=TEndSteady+1e-8;
    if nnz(keep)<100
        error('OpenFASTCVV:TooFewTimeSteps', ...
            'Only %d output steps in [%.1f,%.1f] s.', ...
            nnz(keep),TStartSteady,TEndSteady);
    end
    ChannelsSteady=Channels(keep,:);
    timeSteady=timeAll(keep);
end

function localFile = localizeOFModuleFile(FASTfile,moduleLabel,localName,pathLabels)
% Copy a referenced module input to the work directory; never edit the source.
% Rebase its known dependent-file paths relative to the ORIGINAL module dir.
% OpenFAST uses the containing input file as the base for relative file paths.
    caseDir = fileparts(FASTfile);
    sourceToken = getOFToken(FASTfile,moduleLabel);
    sourceFile = resolveOFPath(caseDir,sourceToken);
    if ~isfile(sourceFile)
        error('OpenFASTCVV:MissingModuleFile', ...
            'Referenced %s file does not exist:\n%s',moduleLabel,sourceFile);
    end

    localFile = fullfile(caseDir,localName);
    if strcmpi(strrep(sourceFile,'\','/'),strrep(localFile,'\','/'))
        error('OpenFASTCVV:ModuleCopyConflict', ...
            'Choose a different local module filename: %s',localName);
    end
    [ok,msg] = copyfile(sourceFile,localFile);
    if ~ok
        error('OpenFASTCVV:ModuleCopyFailed','Cannot copy %s: %s',moduleLabel,msg);
    end

    sourceDir = fileparts(sourceFile);
    % Standard ED/ServoDyn references are quoted. Handle both a single file
    % and a list of structural-control files, preserving labels/comments.
    lines = splitlines(string(fileread(localFile)));
    for jj = 1:numel(pathLabels)
        pattern = ['^\s*((?:"[^"]*"[\s,]*)+)(', ...
            regexptranslate('escape',pathLabels{jj}),'(?:\s.*|$))$'];
        for ii = 1:numel(lines)
            parts = regexp(char(lines(ii)),pattern,'tokens','once');
            if isempty(parts)
                continue;
            end
            pathTokens = regexp(parts{1},'"([^"]*)"','tokens');
            quotedPaths = cell(1,numel(pathTokens));
            for kk = 1:numel(pathTokens)
                fileToken = pathTokens{kk}{1};
                if ~isempty(fileToken) && ...
                        ~any(strcmpi(fileToken,{'unused','none','default'}))
                    fileToken = resolveOFPath(sourceDir,fileToken);
                end
                quotedPaths{kk} = ['"' fileToken '"'];
            end
            lines(ii) = string(sprintf('%s %s', ...
                strjoin(quotedPaths,' '),parts{2}));
            break;
        end
    end
    fid = fopen(localFile,'w');
    if fid < 0
        error('OpenFASTCVV:ModuleWriteFailed','Cannot write %s.',localFile);
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',lines);
    clear cleaner; % close before OpenFAST reads the cloned module
    setOFValue(FASTfile,moduleLabel,localName);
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

function setOFValue(fileName,labelName,newValue)
    lines = splitlines(string(fileread(fileName)));
    labelName = string(labelName);
    found = false;

    for ii = 1:numel(lines)
        line = char(lines(ii));
        lineTrim = strtrim(line);

        if isempty(lineTrim) || startsWith(lineTrim,'---') || ...
                startsWith(lineTrim,'===')
            continue;
        end

        pattern = ['^\s*("[^"]*"|\S+)\s+', ...
            regexptranslate('escape',char(labelName)),'(\s|-|$)'];

        if isempty(regexp(line,pattern,'once'))
            continue;
        end

        labelPattern = ['\s+', ...
            regexptranslate('escape',char(labelName)),'(\s|-|$)'];
        idx = regexp(line,labelPattern,'once');
        rest = strtrim(line(idx+1:end));

        if isnumeric(newValue)
            newToken = sprintf('%.10g',newValue);
        elseif islogical(newValue)
            if newValue
                newToken = 'True';
            else
                newToken = 'False';
            end
        else
            newValue = char(string(newValue));
            if startsWith(newValue,'"') && endsWith(newValue,'"')
                newToken = newValue;
            else
                newToken = ['"' newValue '"'];
            end
        end

        lines(ii) = string(sprintf('%s %s',newToken,rest));
        found = true;
        break;
    end

    if ~found
        error('Parameter %s not found in: \n%s',labelName,fileName);
    end

    fid = fopen(fileName,'w');
    if fid < 0
        error('Cannot write file: \n%s',fileName);
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',lines);
end

function setSubDynCylProp(subFile,propSetID,E,G,rho,thickness)
    lines = splitlines(string(fileread(subFile)));

    headerIdx = find(contains(lines,'PropSetID') & ...
        contains(lines,'YoungE') & contains(lines,'ShearG') & ...
        contains(lines,'MatDens') & contains(lines,'XsecD') & ...
        contains(lines,'XsecT'),1,'first');

    if isempty(headerIdx)
        error('Missing circular section header in: \n%s',subFile);
    end

    found = false;
    for ii = headerIdx+1:numel(lines)
        lineTrim = strtrim(lines(ii));

        if lineTrim == ""
            continue;
        end
        if startsWith(lineTrim,'---') || startsWith(lineTrim,'===')
            break;
        end

        tokens = regexp(char(lineTrim),'\s+','split');
        if numel(tokens) < 6
            continue;
        end

        currentID = str2double(tokens{1});
        if currentID == propSetID
            oldD = str2double(tokens{5});
            lines(ii) = string(sprintf( ...
                '%d %.6e %.6e %.6f %.6f %.6f', ...
                propSetID,E,G,rho,oldD,thickness));
            found = true;
            break;
        end
    end

    if ~found
        error('Missing PropSetID = %d in: \n%s',propSetID,subFile);
    end

    fid = fopen(subFile,'w');
    if fid < 0
        error('Cannot write SubDyn file: \n%s',subFile);
    end
    cleaner = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n',lines);
end
