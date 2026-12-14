%% P01 resistance sensitivity trial
% Run from the MATLAB project root.
addpath('models', 'utils', 'config', 'solvers');

%% 1. Load the saved P01 fit
workspace_path = fullfile('results', 'optimization', 'P01', ...
    'optimization_workspace.mat');
fit = load(workspace_path, 'opt_outputs', 'opt_config', 'clinical');

assert(strcmp(fit.clinical.patient_id, 'P01'), ...
    'The selected workspace must belong to P01.');

saved = fit.opt_outputs;
assert(size(saved.X_sol, 2) == 11 && ~saved.params.scenario_coa, ...
    'Use the saved 11-state PDA-only fit for P01.');

%% 2. Redistribute resistance in a copy of the fitted parameters
params_trial = saved.params;
R_total = params_trial.R_ao + params_trial.R_systemic;
arterial_fraction = 0.03;
params_trial.R_ao = arterial_fraction * R_total;
params_trial.R_systemic = (1 - arterial_fraction) * R_total;

fprintf('Trial R_ao:       %.4f mmHg*s/mL\n', params_trial.R_ao);
fprintf('Trial R_systemic: %.4f mmHg*s/mL\n', params_trial.R_systemic);

%% 3. Run the PDA-only simulation with the optimizer's settings
T = params_trial.T_cardiac;
n_warmup = fit.opt_config.n_warmup;
n_report = fit.opt_config.n_report;

solver_options = odeset('RelTol', 1e-7, 'AbsTol', 1e-8, ...
    'MaxStep', T / 100);

rhs = @(t, X) system_rhs_pda(t, X, params_trial);
[t_full, X_full] = ode15s(rhs, [0, (n_warmup + n_report) * T], ...
    params_trial.X0, solver_options);

report_mask = t_full >= n_warmup * T;
t_trial = t_full(report_mask);
X_trial = X_full(report_mask, :);

%% 4. Calculate the trial outputs
indices = compute_clinical_indices(t_trial, X_trial, ...
    params_trial, fit.clinical, 'P01 resistance trial');
trial = indices.model;

idx = params_trial.idx;
trial_pda_gradient = max(abs(X_trial(:, idx.P_ao) - X_trial(:, idx.P_pa)));

%% 5. Compare the saved fit and the trial
clinical = fit.clinical;

comparison = table( ...
    ["SBP (mmHg)"; "DBP (mmHg)"; "Pulse pressure (mmHg)"; ...
     "MAP (mmHg)"; "SV (mL)"; "Peak PDA gradient (mmHg)"], ...
    [clinical.P_ao_sys_mmHg; clinical.P_ao_dia_mmHg; ...
     clinical.P_ao_sys_mmHg - clinical.P_ao_dia_mmHg; ...
     clinical.P_ao_mean_mmHg; clinical.SV_mL; clinical.dP_pda_mmHg], ...
    [saved.P_ao_sys; saved.P_ao_dia; ...
     saved.P_ao_sys - saved.P_ao_dia; ...
     saved.P_ao_mean; saved.SV_lv; saved.dP_PDA_peak], ...
    [trial.P_ao_sys; trial.P_ao_dia; ...
     trial.P_ao_sys - trial.P_ao_dia; ...
     trial.P_ao_mean; trial.SV_lv; trial_pda_gradient], ...
    'VariableNames', {'Metric', 'Clinical', 'SavedFit', 'Trial'});

disp(comparison);