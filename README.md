# OpenFAST and TOPSIS-CVV for adaptive Kriging

This repository contains the MATLAB implementation of multi-response adaptive Kriging for the NREL 5 MW offshore wind turbine on an OC3 monopile. It covers the **DLC 6.2a-based parked, locked-rotor scenario**. The model uses a steady wind profile and irregular waves. It does not generate a turbulent extreme wind field or implement a full IEC certification analysis.

Each OpenFAST run supplies three response extrema. TOPSIS ranks nonempty Voronoi cells using leave-one-out errors and the fraction of Monte Carlo candidates in each cell. Within the selected cell, a weighted sum of normalized predictive variances determines the next simulation point.

## Run a quick test

Open the repository folder in MATLAB and run

```matlab
smoke_test
```

This test uses synthetic inputs and responses. It checks duplicate exclusion, cell coverage, response weighting and the selected candidate. It requires MATLAB and Statistics and Machine Learning Toolbox only. A successful run prints `TOPSIS-CVV smoke test passed (synthetic data).`

## Set up the OpenFAST case

The reference environment uses MATLAB R2024a on Windows, UQLab 2.1 and OpenFAST v5.0.0. Obtain the following dependencies separately.

| Dependency | Purpose |
| --- | --- |
| [OpenFAST](https://github.com/OpenFAST/openfast) | Run the coupled turbine simulation |
| [OpenFAST regression tests](https://github.com/OpenFAST/r-test) | Supply the OC3 monopile case and baseline files for the matching solver version |
| [OpenFAST MATLAB toolbox](https://github.com/OpenFAST/matlab-toolbox) | Provide `runFAST`, `ReadFASTbinary` and `ReadFASTtext` |
| [UQLab](https://www.uqlab.com/) | Generate the Latin hypercube designs and Monte Carlo candidate pool |
| Statistics and Machine Learning Toolbox | Fit the Gaussian process models using `fitrgp` |
| Parallel Computing Toolbox | Optional for parallel validation |

Keep a **writable working copy** of the model. Under `r-test/glue-codes/openfast/`, keep the full `5MW_Baseline` directory next to `5MW_OC3Mnpl_DLL_WTurb_WavesIrr`. The baseline must include `NRELOffshrBsline5MW_InflowWind_12mps.dat` and the associated blade and airfoil files. Preserve relative module references.

Use the following layout under the repository root, or set the same three environment variables to absolute paths elsewhere. Use paths without spaces for the executable and model because the reference `runFAST` builds a command from those paths.

```matlab
deps = fullfile(pwd,'dependencies');
caseName = '5MW_OC3Mnpl_DLL_WTurb_WavesIrr';
setenv('OPENFAST_EXE',fullfile(deps,'OpenFAST.exe'))
setenv('OPENFAST_TOOLBOX',fullfile(deps,'matlab-toolbox'))
setenv('OPENFAST_FST',fullfile(deps,'r-test','glue-codes','openfast', ...
    caseName,[caseName '.fst']))
```

Make `uqlab` available on the MATLAB path before generating either design. A single nominal run does not require UQLab.

### Check the input deck

Apply the settings below to the working copy before running the model. A stock regression test may have different settings or output channels. The simulator creates a fresh sibling folder for each evaluation, edits only that copy and removes it on success. Failed cases remain available for diagnosis.

| File | Reference settings |
| --- | --- |
| Main `.fst` | `DT=0.01`, `DT_Out=0.05`, `TStart=0`, `OutFileFmt=4`, `ModCoupling=3` |
| AeroDyn | `Wake_Mod=0`, `UA_Mod=0`, `TwrAero=True`, `AoA34=False` |
| ElastoDyn | Include `TipClrnc1`, `TipClrnc2`, `TipClrnc3`, `YawBrTDxt` and `YawBrTDyt` in the first `OutList` before `END` |
| SubDyn | Use `OutSwtch=2`, `NMOutputs=2` and the member rows below. Include `M2N1MKxe` and `M2N1MKye` in `SSOutList` |
| SeaState | `WaveSeed(1)=123456789`, `WaveSeed(2)="RANLUX"`, `WaveDT=0.25`, `WaveNDAmp=True`, `WvDiffQTF=True`, `WvSumQTF=True` |

The order of the two SubDyn member output rows matters. In this mesh, `M2N1` means node 1 of **the second requested member**, physical member 3 at mean sea level. Verify the geometry if using a different mesh.

| MemberID | NOutCnt | NodeCnt |
| ---: | ---: | ---: |
| 2 | 1 | 1 |
| 3 | 1 | 1 |

## Run the study

Start with one simulation at the means of the seven inputs.

```matlab
y = run_nominal()
```

For the full workflow, run the independent validation set and the training sequence. These commands launch **1,110 OpenFAST evaluations** on a fresh run, in addition to the optional nominal case. Each simulation spans 660 s of physical time.

```matlab
validationFile = generate_validation();       % serial, or generate_validation(true)
assert(~isempty(validationFile),'Resume validation before scoring.')
modelFile = train_surrogates();
[scores,pred] = validation_scores(modelFile,validationFile);
disp(scores)
```

Training can run before validation. In this case, run `train_surrogates` again after validation finishes to fill the metric history from the saved training sets. Validation observations never enter the acquisition criterion.

- **Training** starts with 10 Latin hypercube points (seed 1001), then adds 100 points from a pool of 100,000 Monte Carlo candidates (seed 2001). The three independent Gaussian processes use a constant trend, an ARD exponential kernel and a fixed numerical standard deviation of `1e-5` in standardized response units.
- **Validation** uses 1,000 separate Latin hypercube points (seed 0). The parallel option starts four local workers if no pool is active. The serial path uses the same sample design.
- **Restart** uses the same command and unchanged input files. Training saves each addition and validation saves every 20 cases. Keep one training job and one validation job at most per output directory. Archive previous results before changing the solver, input deck or sampling settings.

## Inputs and outputs

The seven independent Gaussian inputs appear in the following column order. The solver converts columns 5 and 6 to SI units when updating SubDyn property set 1.

| Input | Unit used in MATLAB | Mean | Coefficient of variation |
| --- | --- | ---: | ---: |
| Wind speed at 90 m | m/s | 40.375 | 0.10 |
| Significant wave height | m | 8.07 | 0.10 |
| Peak spectral period | s | 11.3 | 0.10 |
| Surface current speed | m/s | 1.20 | 0.10 |
| Young's modulus | 10¹¹ Pa | 2.10 | 0.05 |
| Material density | 10³ kg/m³ | 8.50 | 0.05 |
| Monopile wall thickness | m | 0.060 | 0.03 |

The rotor speed is zero. The initial azimuth is 60°, the yaw offset is 90° and all three blades are feathered to 90°. Wind, wave and current headings are 0°, 30° and 0°. The wind profile uses `WindType=1` with a power-law exponent of 0.2. Irregular waves use `WaveMod=2` and a 3,600 s wave record.

Responses use the interval **60–660 s**. The channel definitions are important when comparing outputs with engineering thresholds.

| Column | Quantity | Unit |
| ---: | --- | --- |
| 1 | Minimum of ElastoDyn `TipClrnc1–3` over blades and time, measured to the yaw axis before any tower-radius correction | m |
| 2 | Maximum horizontal tower-top displacement from `hypot(YawBrTDxt,YawBrTDyt)` | m |
| 3 | Maximum resultant monopile bending moment at mean sea level from `hypot(M2N1MKxe,M2N1MKye)` | kN·m |

The generated `results/` directory holds the validation arrays `x_ver` and `y_ver` and the training archive `Agp_result.mat`. The latter contains `Xs`, `Ys`, `gpmodels` and the cell-ranking history. The historical field `RMSEgp` stores RMSE divided by the observed validation range. `RRgp` stores R² in percent. The `validation_scores` function reports RMSE in physical units, dimensionless NRMSE and R² as a fraction.

This code release covers the parked case and the proposed sampling method. It excludes raw simulation archives, third-party software, input decks and other loading scenarios.
