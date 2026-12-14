%% RUN_LBFGSB_OPTIMIZATION_PDA_COA
% =========================================================================
% L-BFGS-B STYLE BOUNDED OPTIMIZATION — PDA-CoA LPM
%
% PURPOSE:
%   Calibrate influential model parameters (identified from Sobol GSA)
%   by minimizing a weighted normalized least-squares error between
%   simulated and clinical haemodynamic measurements.
%
%   Objective:
%     J = Σ  w_i × ( (sim_i − clin_i) / clin_i )²
%
%   Uses MATLAB fmincon with the 'interior-point' algorithm and parameter
%   bounds — functionally equivalent to L-BFGS-B bounded optimization.
%   ('interior-point' uses a limited-memory BFGS Hessian internally.)
%
% PARAMETERS OPTIMIZED (from Sobol GSA influential set + PDA-CoA physiology):
%   Emax_lv, R_systemic, R_pa, R_shunt_pda, C_ao
%   C_sys is fixed from the patient-specific SV/MAP estimate.
%   To change, edit Section A2 opt_param_names and A3 opt_bounds.
%
% PATIENT 3 CONFIGURATION:
%   - Patient 3 has PDA and a valid measured CoA pressure gradient.
%   - dPCoA = 4.9 mmHg is used as a direct clinical optimization target.
%   - Targets include MAP, SBP, DBP, SV, PDA gradient, and CoA gradient.
%   - Stenosis is fixed from the measured CoA/isthmus diameter area ratio.
%   - The PDA is connected to the distal aorta to represent CoA masking.
% WORKFLOW:
%   1. Load patient clinical data (non-interactive, batch mode)
%   2. Build baseline model parameters
%   3. Run baseline simulation & compute baseline error
%   4. Run bounded quasi-Newton optimization (fmincon)
%   5. Apply optimized parameters & run final simulation
%   6. Save results to CSV
%   7. Generate plots
%   8. Report final CoA clinical outputs
%
% OUTPUT FILES (saved to results/optimization/):
%   optimized_parameters.csv   — optimized vs baseline parameter values
%   objective_history.csv      — J and x per optimizer iteration
%   opt_convergence.png        — objective convergence + parameter traces
%   opt_clinical_comparison.png — before vs after target comparison
%   opt_coa_summary.png        — CoA clinical output summary
%
% IMPORTANT:
%   This script does NOT modify any existing model files.
%   It calls: build_coa_params, system_rhs_pda_coa,
%             compute_clinical_indices, default_parameters
%
% REFERENCES:
%   [1] Nocedal & Wright (2006). Numerical Optimization. Springer.
%   [2] Ortiz-Rangel et al. (2022). Biomed Signal Process Control 71:103151.
%
% AUTHOR:   Optimization Extension — Cardiovascular Simulation Team
% DATE:     2025-01-01
% VERSION:  1.0
% =========================================================================

clear; clc; close all;

%% Add all required paths
addpath('config', 'models', 'solvers', 'utils', 'tests', 'gsa', 'optimization');

fprintf('=================================================================\n');
fprintf('   L-BFGS-B BOUNDED PARAMETER OPTIMIZATION\n');
fprintf('   PDA-CoA Lumped Parameter Cardiovascular Model\n');
fprintf('=================================================================\n\n');

% =========================================================================
%  SECTION A — USER CONFIGURATION  (edit here only)
% =========================================================================

%% A1. Patient selection
csv_path    = fullfile('config', 'patient_data.csv');
patient_idx = 3;    % Patient row index in patient_data.csv (1-based)

%% A2. Parameters to optimize (must match struct field names exactly)
%  5-parameter haemodynamic calibration. CoA anatomy is measured, so it is
%  fixed rather than re-estimated from the same patient's pressure data.
%  Do NOT apply this extended setup to Patient 1.
opt_param_names = {
    'Emax_lv'         % LV peak elastance                   [mmHg/mL]
    'R_total'
    'arterial_fraction'
    'R_pa'            % Pulmonary arterial resistance       [mmHg·s/mL]
    'R_shunt_pda'     % PDA shunt resistance                [mmHg·s/mL]
    'C_ao'            % Proximal aortic compliance          [mL/mmHg]
    'stenosis_pct'    % Effective CoA area reduction        [%]
};

%% A3. Parameter bounds  [lower, upper]
%  Order must match opt_param_names exactly.
%  Chosen from physiological literature (neonatal/paediatric ranges).
opt_bounds = [
%   Lower    Upper
    5.0,     40.0   % Emax_lv      [mmHg/mL]   — allometric range
    1.87,    20.87  % R_total = R_ao + R_systemic   [mmHg·s/mL]
    0.01,    0.30   % arterial_fraction = R_ao /  R_total
    0.05,    12.0   % R_pa         [mmHg·s/mL] — pulmonary arterial resistance
    1.0,     15.0   % R_shunt_pda  [mmHg·s/mL] — PDA shunt resistance
    0.0001,  0.003  % C_ao         [mL/mmHg]
    5.0,    99.0    % stenosis_pct [%]
];
% C_sys is fixed from the clinical SV/MAP estimate.

%% A4. Objective weights — Patient 3 measured haemodynamics
weights.dP_CoA_peak    = 5.0;   % measured Doppler gradient (paper uses 2; raise if still underfit)
weights.MAP            = 10.0;  % Primary calibration target
weights.SV             = 20.0;  % Primary calibration target
weights.SBP            = 2.0;
weights.DBP            = 2.0;
weights.PP             = 0.0;   % Derived check only; avoid double-counting SBP/DBP
weights.dP_PDA         = 1.0;   % Measured PDA Doppler gradient
weights.dP_CoA_mean    = 0.0;   % Not used — no measured mean-sys CoA gradient
weights.Q_CoA_frac     = 0.0;   % Not used — not a direct target for P03
weights.dP_CoA         = 0.0;   % Legacy field — inactive (use dP_CoA_peak instead)
weights.parameter_prior = 0.05;
weights.primary_barrier  = 100.0; % Strong penalty beyond 10% MAP/SV error

%% A4b. Objective mode and primary metrics
objective_mode = 'PDA_CoA_P03_free_stenosis';
primary_optimization_metrics = {'MAP','SBP','DBP','SV','dP_PDA'};

%% A5. Fixed CoA geometry (used if stenosis_pct / coa_length_mm NOT in opt_param_names)
default_stenosis_pct   = 50.0;   % [%]  — later overwritten geometry
default_coa_length_mm  =  5.0;   % [mm] — mid-range scenario

%% A6. Solver settings
n_warmup = 8;     % ODE warm-up cycles (validated: steady-state by cycle 6)
n_report = 2;     % ODE reporting cycles
penalty  = 1e6;   % Objective value returned on ODE/build failure

%% A7. fmincon options
% Algorithm: 'interior-point' is the correct bounded L-BFGS-B equivalent in
% MATLAB's fmincon. It uses a limited-memory BFGS Hessian approximation
% internally with explicit bound constraints.
% Valid fmincon algorithms: 'interior-point', 'sqp', 'active-set',
%                           'trust-region-reflective'
fmincon_opts = optimoptions('fmincon', ...
    'Algorithm',              'interior-point', ...
    'Display',                'iter', ...
    'MaxIterations',          200, ...
    'MaxFunctionEvaluations', 5000, ...
    'OptimalityTolerance',    1e-7, ... 
    'StepTolerance',          1e-8, ...   
    'FiniteDifferenceType',   'central', ...
    'HessianApproximation',   'lbfgs', ...
    'TypicalX', ones(1, numel(opt_param_names)), ...
    'FiniteDifferenceStepSize', 1e-3, ...
    'OutputFcn',              @optimization_output_callback);

%% A8. Output directory
results_dir = fullfile('results', 'optimization');
if ~exist(results_dir, 'dir')
    mkdir(results_dir);
end

% =========================================================================
%  STEP 1 — LOAD PATIENT DATA (non-interactive)
% =========================================================================
fprintf('STEP 1: Loading patient data...\n');

patient_table = readtable(csv_path);
row = patient_table(patient_idx, :);

clinical.patient_id         = row.PatientID{1};
clinical.age_days           = row.Age(1);
clinical.sex                = row.Sex{1};
clinical.height_cm          = row.TB(1);
clinical.weight_g           = row.BB(1);
clinical.BSA_m2             = row.BSA(1);
clinical.HR_bpm             = row.HeartRate(1);
clinical.SV_mL              = row.StrokeVolume(1);
clinical.P_ao_sys_mmHg      = row.SSAP(1);
clinical.P_ao_dia_mmHg      = row.SDAP(1);
clinical.P_ao_mean_mmHg     = row.MAP(1);
clinical.D_shunt_pda_mm     = row.DPDA(1);
clinical.D_coa_mm           = row.DCoA(1);
clinical.D_aao_mm           = row.DAAo(1);
clinical.D_dta_mm           = row.DDTA(1);
clinical.D_isthmus_mm       = row.DIsthmus(1);
clinical.D_dao_mm           = row.DDAo(1);
clinical.D_aov_mm           = row.DAoV(1);
clinical.D_pv_mm            = row.DPV(1);
clinical.v_aov_ms           = row.vAoV(1);
clinical.v_pv_psax_ms       = row.vPVpsax(1);
clinical.v_pv_supra_ms      = row.vPVsupra(1);
clinical.v_pda_ms           = row.vPDA(1);
clinical.v_coa_ms           = row.vCoA(1);
clinical.pda_direction      = row.ArahAliranPDA(1);
clinical.dP_aov_mmHg        = row.dPAoV(1);
clinical.dP_pv_mmHg         = row.dPPV(1);
clinical.dP_pda_mmHg        = row.dPPDA(1);
clinical.dP_coa_mmHg        = row.dPCoA(1);

CO_mLs = (clinical.SV_mL * clinical.HR_bpm) / 60;
clinical.CO_Lmin = CO_mLs * (60 / 1000);
clinical.CO_mLs  = CO_mLs;

if clinical.pda_direction == 1
    clinical.P_pa_est_mmHg = max(clinical.P_ao_mean_mmHg - clinical.dP_pda_mmHg, 5);
else
    clinical.P_pa_est_mmHg = clinical.P_ao_mean_mmHg;
end

fprintf('  Patient: %s | HR: %d bpm | MAP: %.1f mmHg | SV: %.2f mL\n', ...
    clinical.patient_id, clinical.HR_bpm, clinical.P_ao_mean_mmHg, clinical.SV_mL);
fprintf('  Clinical CoA gradient (echo): %.1f mmHg\n', clinical.dP_coa_mmHg);

% Validate measured CoA gradient for use as optimization target
clinical.has_measured_coa_gradient = is_valid_clinical_target(clinical.dP_coa_mmHg);
if clinical.has_measured_coa_gradient
    fprintf('  Clinical CoA gradient target: %.1f mmHg\n\n', clinical.dP_coa_mmHg);
else
    fprintf('  WARNING: dP_coa_mmHg is not a valid clinical target (%.4g). dP_CoA_peak excluded from objective.\n\n', ...
        clinical.dP_coa_mmHg);
end

% Anatomical area reduction estimated from the narrowest CoA diameter and
% isthmus reference diameter. This supplies an anatomy-based initial guess;
% the optimizer only explores the constrained severe-anatomy interval.
coa_ref_diam_mm = clinical.D_isthmus_mm;
clinical.D_coa_ref_mm = coa_ref_diam_mm;
if ~isfinite(coa_ref_diam_mm) || coa_ref_diam_mm <= clinical.D_coa_mm
    coa_ref_diam_mm = clinical.D_dta_mm;
end
clinical.stenosis_area_pct = 100 * (1 - (clinical.D_coa_mm / coa_ref_diam_mm)^2);
default_stenosis_pct = max(0.1, min(99.5, clinical.stenosis_area_pct));
fprintf('  Anatomy-derived CoA area reduction: %.2f%% (DCoA %.2f mm / reference %.2f mm)\n\n', ...
    default_stenosis_pct, clinical.D_coa_mm, coa_ref_diam_mm);

% =========================================================================
%  STEP 2 — BUILD BASELINE PARAMETERS
% =========================================================================
fprintf('STEP 2: Building baseline patient parameters...\n');

% Pass patient BW for allometric scaling (Pennati & Fumero 2000)
BW_neo_kg_opt = clinical.weight_g / 1000;   % [g] → [kg]
params_default = default_parameters(BW_neo_kg_opt);
uc = unit_conversion();

% Calibrate from clinical data — mirrors build_patient_params v2.0 (silent)
params_base = params_default;
params_base.HR_bpm    = clinical.HR_bpm;
params_base.T_cardiac = 60 / clinical.HR_bpm;
params_base.Ts1       = 0.3  * sqrt(params_base.T_cardiac);
params_base.Ts2       = 0.45 * sqrt(params_base.T_cardiac);
params_base.R_systemic = clinical.P_ao_mean_mmHg / clinical.CO_mLs;

% 2b. Pulmonary vascular resistance — clinical override
% Allometric b=-1.00 gives R_pa ≈ 3.55 for 987g; clinical P_pa implies ~0.21.
% Assume Qp/Qs ≈ 1.5 for significant L→R PDA (Rudolph 2001).
Q_pul_est_mLs         = clinical.CO_mLs * 1.5;
P_pv_est_mmHg         = max(clinical.P_pa_est_mmHg - 5, 3);
params_base.R_pa       = max(0.05, min(2.0, ...
    (clinical.P_pa_est_mmHg - P_pv_est_mmHg) / Q_pul_est_mLs));
params_base.R_pv_veins = params_base.R_pa;

% 2c. Systemic venous compliance — clinical override
% Allometric gives C_sys ≈ 0.005 mL/mmHg — starves LV preload (SV ≈ 1.5 mL).
% Clinical estimate: C_sys ≈ SV / (MAP - P_ra_ref),  P_ra_ref = 4 mmHg.
C_sys_clinical          = clinical.SV_mL / max(clinical.P_ao_mean_mmHg - 4, 1);
params_base.C_sys       = max(0.02, min(0.5, C_sys_clinical));

P_lv_target    = clinical.P_ao_mean_mmHg * 1.30;
params_base.Emax_lv = max(3.0, min(20.0, P_lv_target / clinical.SV_mL));
params_base.Emin_lv = params_base.Emax_lv * 0.05;
params_base.Emax_rv = max(1.5, min(12.0, params_base.Emax_lv * 0.5));
params_base.Emin_rv = params_base.Emax_rv * 0.05;

% Doppler-derived PDA resistance (Doppler-only; HP discarded — see build_patient_params.m)
D_pda_m      = clinical.D_shunt_pda_mm * uc.mm_to_m;
A_pda_m2     = pi * (D_pda_m / 2)^2;
Q_pda_vel    = max(A_pda_m2 * clinical.v_pda_ms * uc.m3s_to_mLs, 0.5);
R_pda_Doppl  = clinical.dP_pda_mmHg / Q_pda_vel;
params_base.R_shunt_pda = max(0.5, min(20, R_pda_Doppl));
params_base.P_pa_target_mmHg = clinical.P_pa_est_mmHg;

params_base.X0(params_base.idx.P_ao)  = clinical.P_ao_mean_mmHg;
params_base.X0(params_base.idx.P_sys) = clinical.P_ao_mean_mmHg;
params_base.X0(params_base.idx.P_pa)  = clinical.P_pa_est_mmHg;
params_base.X0(params_base.idx.P_pv)  = P_pv_est_mmHg;
params_base.X0(params_base.idx.P_la)  = max(P_pv_est_mmHg - 1, 2);

fprintf('  R_systemic (baseline):       %.4f mmHg·s/mL\n', params_base.R_systemic);
fprintf('  R_pa       (clin override):  %.4f mmHg·s/mL  (allometric: %.4f)\n', ...
    params_base.R_pa, params_default.R_pa);
fprintf('  C_sys      (clin override):  %.4f mL/mmHg    (allometric: %.4f)\n', ...
    params_base.C_sys, params_default.C_sys);
fprintf('  C_ao       (baseline):       %.6f mL/mmHg\n',   params_base.C_ao);
fprintf('  Emax_lv    (baseline):       %.4f mmHg/mL\n\n', params_base.Emax_lv);

% Diagnostic: verify R_shunt_pda is physiologically meaningful
Q_pda_check = clinical.dP_pda_mmHg / params_base.R_shunt_pda;
fprintf('  R_shunt_pda (Doppler): %.4f mmHg·s/mL\n', params_base.R_shunt_pda);
fprintf('    D_PDA=%.2f mm | v_PDA=%.2f m/s | dP_PDA=%.1f mmHg\n', ...
    clinical.D_shunt_pda_mm, clinical.v_pda_ms, clinical.dP_pda_mmHg);
fprintf('    Q_PDA check: dP/R = %.2f mL/s  |  Doppler A×v = %.2f mL/s\n\n', ...
    Q_pda_check, A_pda_m2 * clinical.v_pda_ms * uc.m3s_to_mLs);

% =========================================================================
%  STEP 3 — BUILD OPTIMIZATION CONFIG STRUCT
% =========================================================================
fprintf('STEP 3: Configuring optimization...\n');

% Extract bounds into separate lb / ub vectors for fmincon
lb = opt_bounds(:, 1);
ub = opt_bounds(:, 2);

% Build the config struct passed to the objective function
opt_config.param_names      = opt_param_names;
opt_config.fixed_params     = params_base;
opt_config.clinical         = clinical;
opt_config.stenosis_pct     = default_stenosis_pct;
opt_config.coa_length_mm    = default_coa_length_mm;
opt_config.weights          = weights;
opt_config.n_warmup         = n_warmup;
opt_config.n_report         = n_report;
opt_config.penalty          = penalty;
opt_config.lb = lb;
opt_config.ub = ub;

% Build initial guess x0 from the baseline params (centre of bounds where unknown)
x0 = zeros(length(opt_param_names), 1);
for k = 1:length(opt_param_names)
    pname = opt_param_names{k};
    switch pname
        case 'R_systemic',    x0(k) = params_base.R_systemic;
        case 'R_total'
            x0(k) = params_base.R_ao + params_base.R_systemic;
        case 'arterial_fraction'
            x0(k) = params_base.R_ao / ...
                (params_base.R_ao + params_base.R_systemic);
        case 'C_sys',         x0(k) = params_base.C_sys;
        case 'Emax_lv',       x0(k) = params_base.Emax_lv;
        case 'stenosis_pct',  x0(k) = default_stenosis_pct;
        case 'coa_length_mm', x0(k) = default_coa_length_mm;
        case 'R_shunt_pda',   x0(k) = params_base.R_shunt_pda;
        case 'C_ao',          x0(k) = params_base.C_ao;
        case 'R_pa',          x0(k) = params_base.R_pa;
        otherwise,            x0(k) = (lb(k) + ub(k)) / 2;
    end
    % Clamp x0 to bounds
    x0(k) = max(lb(k), min(ub(k), x0(k)));
end

opt_config.x_reference = x0;

% Optimize dimensionless variables z in [0,1]. This is essential because
% C_ao (~1e-3) and stenosis_pct (~1e2) differ by five orders of magnitude.
z0 = (x0 - lb) ./ (ub - lb);
to_physical = @(z) lb + z .* (ub - lb);

fprintf('  Optimizing %d parameters:\n', length(opt_param_names));
fprintf('  %-18s  %10s  %8s  %8s\n', 'Parameter', 'x0', 'LB', 'UB');
fprintf('  %s\n', repmat('-', 1, 50));
for k = 1:length(opt_param_names)
    fprintf('  %-18s  %10.4f  %8.4f  %8.4f\n', opt_param_names{k}, x0(k), lb(k), ub(k));
end
fprintf('\n');

% =========================================================================
%  STEP 4 — BASELINE SIMULATION (pre-optimization)
% =========================================================================
fprintf('STEP 4: Running baseline simulation (pre-optimization)...\n');

[J_baseline, baseline_outputs] = objective_lbfgsb_pda_coa(x0, opt_config);
fprintf('  Baseline objective J = %.6f\n\n', J_baseline);

if isempty(baseline_outputs)
    error('RUN_LBFGSB: Baseline simulation failed. Check parameters and patient data.');
end

% =========================================================================
%  STEP 5 — RUN OPTIMIZATION
% =========================================================================
fprintf('STEP 5: Running bounded L-BFGS-B style optimization (fmincon interior-point)...\n');
fprintf('  This will print iteration details below.\n');
fprintf('  fmincon algorithm: interior-point (limited-memory BFGS Hessian)\n\n');

% Shared storage for the output callback
global OPT_HISTORY_Z OPT_HISTORY_J OPT_ITER_COUNT;
OPT_HISTORY_Z   = z0';         % 1 × D, normalized
OPT_HISTORY_J   = J_baseline;  % 1 × 1
OPT_ITER_COUNT  = 0;

obj_func = @(z) objective_lbfgsb_pda_coa(to_physical(z), opt_config);

t_opt_start = tic;

[z_opt, J_opt, exitflag, output_struct] = fmincon( ...
    obj_func, z0, ...      % objective and normalized initial point
    [], [], [], [], ...    % no linear constraints
    zeros(size(z0)), ones(size(z0)), ... % normalized bounds
    [], ...                % no nonlinear constraints
    fmincon_opts);

t_opt_elapsed = toc(t_opt_start);

fprintf('\n  Optimization finished in %.1f s (%d iterations, %d func evals)\n', ...
    t_opt_elapsed, output_struct.iterations, output_struct.funcCount);
fprintf('  Exit flag: %d  (%s)\n\n', exitflag, exit_flag_message(exitflag));

% Convert optimizer result and history back to physical units
x_opt = to_physical(z_opt);
z_history = OPT_HISTORY_Z;
x_history = lb' + z_history .* (ub - lb)';
J_history  = OPT_HISTORY_J;  % n_iter × 1

% =========================================================================
%  STEP 6 — POST-OPTIMIZATION SIMULATION
% =========================================================================
fprintf('STEP 6: Running final simulation with optimized parameters...\n');

[J_final, opt_outputs] = objective_lbfgsb_pda_coa(x_opt, opt_config);
fprintf('  Final objective J = %.6f  (improvement: %.2f%%)\n\n', ...
    J_final, 100 * (J_baseline - J_final) / max(J_baseline, eps));

if isempty(opt_outputs)
    error('P03 final simulation failed. No new fit was saved.');
end

params_opt = opt_outputs.params;
stenosis_opt = opt_outputs.stenosis_pct;
coa_length_opt = opt_outputs.coa_length_mm;

% =========================================================================
%  STEP 7 — SAVE RESULTS TO CSV
% =========================================================================
fprintf('STEP 7: Saving results...\n');

% --- 7a. Optimized parameters table ---
rows = {};
for k = 1:length(opt_param_names)
    pname = opt_param_names{k};
    rows{end+1, 1} = pname;        %#ok<SAGROW>
    rows{end, 2}   = x0(k);        % Baseline (initial x0)
    rows{end, 3}   = x_opt(k);     % Optimized
    rows{end, 4}   = lb(k);        % Lower bound
    rows{end, 5}   = ub(k);        % Upper bound
    rows{end, 6}   = 100 * (x_opt(k) - x0(k)) / x0(k);  % % change
end

T_params = cell2table(rows, ...
    'VariableNames', {'Parameter', 'Baseline', 'Optimized', 'LB', 'UB', 'ChangePercent'});
params_csv = fullfile(results_dir, 'optimized_parameters.csv');
writetable(T_params, params_csv);
fprintf('  Saved: %s\n', params_csv);

% --- 7b. Objective history ---
n_iter_rec = length(J_history);
iter_nums  = (1:n_iter_rec)';
hist_table_data = [num2cell(iter_nums), num2cell(J_history(:)), num2cell(x_history)];
hist_headers = [{'Iteration', 'J'}, opt_param_names(:)'];
T_history = cell2table(hist_table_data, 'VariableNames', hist_headers);
history_csv = fullfile(results_dir, 'objective_history.csv');
writetable(T_history, history_csv);
fprintf('  Saved: %s\n', history_csv);

% --- 7c. Full workspace ---
mat_path = fullfile(results_dir, 'optimization_workspace.mat');

% Extract objective breakdowns from simulation outputs
objective_breakdown_baseline = [];
objective_breakdown_final    = [];
if isstruct(baseline_outputs) && isfield(baseline_outputs, 'objective_breakdown')
    objective_breakdown_baseline = baseline_outputs.objective_breakdown;
end
if isstruct(opt_outputs) && isfield(opt_outputs, 'objective_breakdown')
    objective_breakdown_final = opt_outputs.objective_breakdown;
end

save(mat_path, 'x_opt', 'x0', 'z_opt', 'z0', 'J_opt', 'J_baseline', 'J_final', ...
    'x_history', 'J_history', 'opt_config', 'clinical', 'params_opt', ...
    'stenosis_opt', 'coa_length_opt', 'baseline_outputs', 'opt_outputs', ...
    'objective_mode', 'weights', 'primary_optimization_metrics', ...
    'objective_breakdown_baseline', 'objective_breakdown_final', ...
    'opt_param_names', 'opt_bounds');
fprintf('  Saved: %s\n\n', mat_path);

% =========================================================================
%  STEP 8 — GENERATE PLOTS
% =========================================================================
fprintf('STEP 8: Generating plots...\n');

plot_optimization_results(baseline_outputs, opt_outputs, clinical, ...
    x_history, J_history, opt_param_names, results_dir);

fprintf('\n');

% =========================================================================
%  STEP 9 — FINAL OPTIMIZATION REPORT
% =========================================================================
fprintf('=========================================================================\n');
fprintf('   OPTIMIZATION RESULTS: %s PDA-CoA\n', clinical.patient_id);
fprintf('=========================================================================\n');

% ---- Describe the run from the actual configuration -------------------
% Targets carried by the objective = those with weight > 0
tgt_map = { 'MAP',         'MAP';
            'SBP',         'SBP';
            'DBP',         'DBP';
            'SV',          'SV';
            'dP_PDA',      'dP_PDA_peak';
            'dP_CoA_peak', 'dP_CoA_peak';
            'PP',          'PP (derived)' };
active_targets = {};
for i = 1:size(tgt_map, 1)
    f = tgt_map{i, 1};
    if isfield(weights, f) && weights.(f) > 0
        active_targets{end+1} = tgt_map{i, 2}; %#ok<SAGROW>
    end
end

if ismember('stenosis_pct', opt_param_names)
    sten_mode = 'calibrated to measured gradient';
else
    sten_mode = 'fixed from measured diameters';
end
if ismember('coa_length_mm', opt_param_names)
    len_mode = 'calibrated';
else
    len_mode = 'fixed, not optimized';
end

fprintf('   Objective mode:    %s\n', objective_mode);
fprintf('   Active parameters: %s\n', strjoin(opt_param_names(:)', ', '));
fprintf('   Clinical targets:  %s\n', strjoin(active_targets, ', '));
fprintf('   CoA stenosis:      %s\n', sten_mode);
fprintf('   CoA length:        %s\n', len_mode);
fprintf('   Clinical dP_CoA:   %.1f mmHg\n', clinical.dP_coa_mmHg);
fprintf('=========================================================================\n\n');

% Warn if any parameter finished on a bound
at_bound = (z_opt(:) < 1e-3) | (z_opt(:) > 1 - 1e-3);
if any(at_bound)
    fprintf('   WARNING: parameter(s) at a bound: %s\n', ...
        strjoin(opt_param_names(at_bound)', ', '));
    fprintf('            The fit may be limited by the bounds in Section A3.\n\n');
end

% ---- Comparison table -------------------------------------------------
def_nan = @(s, f) get_val_safe(s, f);
pct_err = @(sim, clin) 100 * (sim - clin) / max(abs(clin), eps);

target_names  = {'MAP','SBP','DBP','PP (derived)','SV','dP_PDA_peak','dP_CoA_peak'};
weight_fields = {'MAP','SBP','DBP','PP','SV','dP_PDA','dP_CoA_peak'};
output_fields = {'P_ao_mean','P_ao_sys','P_ao_dia','PP','SV_lv','dP_PDA_peak','DeltaP_coa_peak'};
target_clin = [clinical.P_ao_mean_mmHg; clinical.P_ao_sys_mmHg; ...
    clinical.P_ao_dia_mmHg; clinical.P_ao_sys_mmHg - clinical.P_ao_dia_mmHg; ...
    clinical.SV_mL; clinical.dP_pda_mmHg; clinical.dP_coa_mmHg];

fprintf('  CLINICAL AGREEMENT  (Role: Target = in objective, Check = not fitted)\n');
fprintf('  %-14s %-7s %9s %9s %9s %12s\n', ...
    'Variable', 'Role', 'Clinical', 'Pre-Opt', 'Post-Opt', 'Error');
fprintf('  %s\n', repmat('-', 1, 66));
for i = 1:numel(target_names)
    pre_i  = def_nan(baseline_outputs, output_fields{i});
    post_i = def_nan(opt_outputs,      output_fields{i});
    if isfield(weights, weight_fields{i}) && weights.(weight_fields{i}) > 0
        role = 'Target';
    else
        role = 'Check';
    end
    fprintf('  %-14s %-7s %9.3f %9.3f %9.3f %11.2f%%\n', ...
        target_names{i}, role, target_clin(i), pre_i, post_i, ...
        pct_err(post_i, target_clin(i)));
end
fprintf('  %s\n\n', repmat('-', 1, 66));

% ---- Interaction outputs ----------------------------------------------
fprintf('  CoA/PDA interaction outputs:\n');
fprintf('    Proximal aortic mean       = %.2f mmHg\n', def_nan(opt_outputs, 'P_ao_proximal_mean'));
fprintf('    Distal aortic mean         = %.2f mmHg\n', def_nan(opt_outputs, 'P_ao_distal_mean'));
fprintf('    Mean-systolic dP_CoA       = %.2f mmHg\n', def_nan(opt_outputs, 'DeltaP_coa_mean_sys'));
fprintf('    Q_CoA / Q_total            = %.3f\n',      def_nan(opt_outputs, 'Q_coa_fraction'));
fprintf('    Predicted severity         = %s\n',        get_str_safe(opt_outputs, 'predicted_CoA_severity'));
fprintf('    PDA modifier               = %s\n\n',      get_str_safe(opt_outputs, 'pda_modifier_note'));

% ---- Objective and geometry -------------------------------------------
fprintf('  Objective J:    Baseline = %.6f  |  Final = %.6f\n', J_baseline, J_final);
fprintf('  Improvement:    %.2f%%\n\n', 100 * (J_baseline - J_final) / max(J_baseline, eps));

fprintf('  CoA geometry:\n');
fprintf('    Anatomy-derived stenosis = %.2f%%  (DCoA / reference diameter)\n', clinical.stenosis_area_pct);
fprintf('    Final stenosis_pct       = %.2f%%  (%s)\n', stenosis_opt, sten_mode);
fprintf('    coa_length_mm            = %.2f mm  (%s)\n\n', coa_length_opt, len_mode);
fprintf('  Results saved to: %s/\n', results_dir);
fprintf('=========================================================================\n');

%% =========================================================================
%  LOCAL FUNCTIONS
%% =========================================================================

function stop = optimization_output_callback(z, optimValues, state)
% Records normalized z and J at each fmincon iteration.
    global OPT_HISTORY_Z OPT_HISTORY_J OPT_ITER_COUNT;
    stop = false;
    if strcmp(state, 'iter')
        OPT_ITER_COUNT  = OPT_ITER_COUNT + 1;
        OPT_HISTORY_J   = [OPT_HISTORY_J;   optimValues.fval];
        OPT_HISTORY_Z   = [OPT_HISTORY_Z;   z(:)'];
    end
end

function msg = exit_flag_message(flag)
% Human-readable fmincon exit flag description
    switch flag
        case  1,  msg = 'Converged to solution';
        case  2,  msg = 'Step size below StepTolerance';
        case  0,  msg = 'Max iterations/evaluations reached';
        case -1,  msg = 'Stopped by output function';
        case -2,  msg = 'No feasible point found';
        otherwise, msg = 'Unknown exit flag';
    end
end

function val = get_val_safe(s, fname)
    if isstruct(s) && isfield(s, fname) && isnumeric(s.(fname))
        val = s.(fname);
    else
        val = NaN;
    end
end

function val = get_str_safe(s, fname)
    if isstruct(s) && isfield(s, fname)
        val = char(s.(fname));
    else
        val = 'N/A';
    end
end

function tf = is_valid_clinical_target(x)
% Returns true if x is a finite, positive scalar — valid as an optimization target.
    tf = ~isempty(x) && isnumeric(x) && isscalar(x) && isfinite(x) && ~isnan(x) && x > 0;
end
