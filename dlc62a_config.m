function [cfg,X_m,X_cov] = dlc62a_config()
%DLC62A_CONFIG Fixed study settings and local OpenFAST dependencies.
% Set the three environment variables in README.md, or use the default
% layout under dependencies/. Keep the input deck separate from results.
root = fileparts(mfilename('fullpath'));
deps = fullfile(root,'dependencies');
cfg.FASTexe = getenv('OPENFAST_EXE');
if isempty(cfg.FASTexe)
    cfg.FASTexe = fullfile(deps,'OpenFAST.exe');
end
cfg.baseFASTfile = getenv('DLC62A_FST');
if isempty(cfg.baseFASTfile)
    name = '5MW_OC3Mnpl_DLL_WTurb_WavesIrr';
    cfg.baseFASTfile = fullfile(deps,'r-test','glue-codes','openfast',name,[name '.fst']);
end
toolbox = getenv('OPENFAST_TOOLBOX');
if isempty(toolbox), toolbox = fullfile(deps,'matlab-toolbox'); end
if isfolder(toolbox), addpath(genpath(toolbox)); end
for name = {'runFAST','ReadFASTbinary','ReadFASTtext'}
    if isempty(which(name{1}))
        error('DLC62a:Toolbox','Cannot find %s. Check OPENFAST_TOOLBOX.',name{1});
    end
end
if any(isspace([cfg.FASTexe cfg.baseFASTfile]))
    error('DLC62a:Spaces','Use paths without spaces for the executable and model with runFAST.');
end
cfg.outputDir = fullfile(root,'results');
cfg.TStartSteady = 60;    % Same response window as mean and N1000 reference
cfg.TMax = 660;
cfg.WaveTMax = 3600;
cfg.CurrentDirectionDeg = 0;
cfg.RotorAzimuthDeg = 60;
cfg.ClearanceOutput = 'ElastoDyn_TipClrnc';
cfg.StrictParkedAeroDyn = true;
cfg.DeleteCaseAfterSuccess = true;
cfg.InitialSeed = 1001;
cfg.CandidateSeed = 2001;
cfg.OperationState = 'Parked-locked';
cfg.TableWindModel = 'EWM';
cfg.SimulatedWindModel = 'Steady';
cfg.YawMisalignmentDeg = 90;
cfg.WindDirectionDeg = 0;
cfg.WaveDirectionDeg = 30;
cfg.FeatherPitchDeg = 90;
cfg.RotorState = 'Parked-locked';

% Seven independent normal inputs. E and density use 1e11 Pa and 1e3 kg/m^3.
X_m = [40.375 8.07 11.3 1.2 2.10 8.5 0.06];
X_cov = [0.10 0.10 0.10 0.10 0.05 0.05 0.03];
if ~isfile(cfg.FASTexe)
    error('DLC62a:MissingOpenFAST','Executable missing: %s',cfg.FASTexe);
end
if ~isfile(cfg.baseFASTfile)
    error('DLC62a:MissingBaseFAST','OpenFAST main file missing: %s',cfg.baseFASTfile);
end
if cfg.TMax<=cfg.TStartSteady || cfg.WaveTMax<cfg.TMax
    error('DLC62a:InvalidTimeWindow','TMax/WaveTMax/time window is invalid.');
end

% Check the physical inputs before starting a simulation or reusing a run.
makePhysicsSignature(cfg,X_m,X_cov);
end
