%% MAIN_PDA_LPM
% =================================================================
% PDA LUMPED PARAMETER MODEL — FINAL SIMULATION
% Based on: Ortiz-Rangel et al. (2022), Biomed Signal Process Control 71:103151
%
% PURPOSE:
%   1. Load patient data and auto-detect disease mode (PDA_only vs PDA_CoA).
%   2. Build patient-specific LPM parameters; optionally apply optimised
%      parameters from results/optimization/optimization_workspace.mat.
%   3. Simulate PDA-only cardiovascular physiology (baseline) using
%      system_rhs_pda.m.
%   4. For PDA-CoA patients only: simulate virtual CoA scenarios
%      (stenosis × length combinations) using system_rhs_pda_coa.m, then
%      classify CoA severity from the simulated pressure gradient.
%
% DISEASE MODE DETECTION (automatic — no user input required):
%   PDA_only — dP_coa_mmHg <= 0  AND  D_coa_mm <= 0  AND  v_coa_ms <= 0
%              RHS: system_rhs_pda.m   CoA module: NOT activated.
%              Final outputs: MAP and SV only.
%   PDA_CoA  — any CoA measurement present in the clinical record.
%              RHS: system_rhs_pda_coa.m for each CoA scenario.
%              Final outputs: full haemodynamic + CoA severity table.
%
% OUTPUT SELECTION (P01 / P02 — PDA_only):
%   - Final table shows MAP and SV only.
%   - No CoA is reported with 0 mmHg by convention. Lesion geometry is N/A.
%   - stenosis_pct from optimization_workspace.mat is silently ignored.
%   - CoA plots are not generated.
%
% OUTPUT SELECTION (P03 — PDA_CoA):
%   - Full CoA scenario severity table and haemodynamic comparison.
%   - Existing PDA-CoA workflow preserved unchanged.
%
% USAGE: Run this script from the pda_lpm/ directory.
%
% REFERENCES:
%   [1] Ortiz-Rangel et al. (2022). Biomed Signal Process Control 71:103151.
%   [2] Keshavarz-Motamed et al. (2011). J Biomech 44:2817–2825.
%   [3] Baumgartner et al. (2010). Eur Heart J 31(19):2369–2417.
%
% AUTHOR:   Cardiovascular Simulation Team
% DATE:     2025-01-01
% VERSION:  4.0  — disease-mode routing; PDA-only / PDA-CoA conditional pipeline
% =================================================================

clear; clc; close all;

%% Configuration
% Set to true to load and apply saved optimised parameters before simulation.
% Set to false to run the baseline LPM from clinical data only.
use_optimized_parameters = true;

%% Add all subdirectory paths
addpath('config', 'models', 'solvers', 'utils', 'tests', 'optimization');

fprintf('=================================================================\n');
fprintf('   PDA LPM — FINAL SIMULATION\n');
fprintf('   Ortiz-Rangel et al. (2022), Biomed Signal Process Control\n');
fprintf('=================================================================\n\n');

%% =========================================================================
%  STEP 1 — LOAD PATIENT DATA
% =========================================================================
fprintf('STEP 1: Loading patient data...\n');

csv_path = fullfile('config', 'patient_data.csv');
[clinical, ~] = load_patient_data(csv_path);

%% =========================================================================
%  STEP 2 — DETECT DISEASE MODE
%  Criteria for PDA_only: no CoA pressure gradient, no CoA diameter,
%  and no CoA Doppler velocity recorded (all <= 0 or zero in CSV).
%  Patients with any positive CoA measurement are routed to PDA_CoA mode.
% =========================================================================
fprintf('STEP 2: Detecting disease mode...\n');

is_pda_only = (clinical.dP_coa_mmHg <= 0) && ...
              (clinical.D_coa_mm     <= 0) && ...
              (clinical.v_coa_ms     <= 0);

if is_pda_only
    disease_mode = 'PDA_only';
    fprintf('  Disease mode: PDA_only\n');
    fprintf('  PDA-only patient detected.\n');
    fprintf('  CoA geometry parameters are ignored for this patient.\n\n');
else
    disease_mode = 'PDA_CoA';
    fprintf('  Disease mode: PDA_CoA (CoA measurements detected — virtual CoA simulation enabled).\n\n');
end

%% =========================================================================
%  STEP 3 — BUILD PATIENT-SPECIFIC PARAMETERS
% =========================================================================
fprintf('STEP 3: Building patient-specific LPM parameters...\n');

BW_neo_kg      = clinical.weight_g / 1000;   % [g] → [kg]
params_default = default_parameters(BW_neo_kg);
params_pda     = build_patient_params(clinical, params_default);

%% =========================================================================
%  STEP 3b — APPLY OPTIMISED PARAMETERS (controlled by use_optimized_parameters)
%  For PDA_only patients: apply only Emax_lv, Emin_lv, Emax_rv, Emin_rv,
%    and R_systemic.  stenosis_pct / coa_length_mm are silently ignored
%    because the CoA module is not activated for PDA-only patients.
%  For PDA_CoA patients: apply all available optimised parameters.
%
%  Preferred source : results/optimization/optimization_workspace.mat
%  Fallback source  : results/optimization/optimized_parameters.csv
%  If neither exists: print warning and continue with baseline parameters.
% =========================================================================
pda_fit             = [];
opt_loaded          = false;   % whether any optimised params were successfully loaded
applied_params_list = {};      % names of parameters actually written to params_pda

if use_optimized_parameters && is_pda_only
    opt_workspace = fullfile(fileparts(mfilename('fullpath')), ...
    'results', 'optimization', 'optimization_workspace.mat');
    fprintf('  Loading fit from: %s\n', opt_workspace);
    if ~isfile(opt_workspace)
        error('Run run_lbfgsb_optimization_pda_only for %s first. Missing %s.', ...
            clinical.patient_id, opt_workspace);
    end
    ws_opt = load(opt_workspace, 'clinical', 'objective_mode', 'opt_outputs', 'opt_config');
    if ~all(isfield(ws_opt, {'clinical', 'objective_mode', 'opt_outputs', 'opt_config'})) || ...
            ~strcmp(ws_opt.clinical.patient_id, clinical.patient_id) || ...
            ~strcmp(ws_opt.objective_mode, 'PDA_only') || ...
            ~all(isfield(ws_opt.opt_outputs, {'params', 't_sol', 'X_sol', 'P_ao_mean', 'SV_lv'}))
        error('The workspace does not contain a matching PDA-only fit for %s.', clinical.patient_id);
    end
    pda_fit = ws_opt.opt_outputs;
    params_pda = pda_fit.params;
    applied_params_list = ws_opt.opt_config.param_names;
    opt_loaded = true;
    fprintf('  Loaded complete PDA-only fit for %s from %s\n', ...
        clinical.patient_id, opt_workspace);
elseif use_optimized_parameters

    opt_workspace = fullfile('results', 'optimization', 'optimization_workspace.mat');
    opt_csv_path  = fullfile('results', 'optimization', 'optimized_parameters.csv');

    if exist(opt_workspace, 'file')
        %% --- PRIMARY PATH: load from workspace .mat ---
        fprintf('  Loading optimised parameters from: %s\n', opt_workspace);
        ws_opt = load(opt_workspace);

        if isfield(ws_opt, 'x_opt') && isfield(ws_opt, 'opt_config')
            x_opt_loaded         = ws_opt.x_opt;
            opt_cfg              = ws_opt.opt_config;
            opt_cfg.fixed_params = params_pda;   % freshly built patient params as base

            [params_opt_raw, ~, ~] = apply_optimized_params(x_opt_loaded, opt_cfg);

            params_pda = params_opt_raw;
            applied_params_list = opt_cfg.param_names;
            opt_loaded = true;

        else
            fprintf('  WARNING: optimization_workspace.mat missing x_opt or opt_config.\n');
            fprintf('           Using calibrated baseline parameters.\n');
        end

    elseif exist(opt_csv_path, 'file')
        %% --- FALLBACK PATH: load from optimized_parameters.csv ---
        fprintf('  Workspace .mat not found. Loading from CSV fallback: %s\n', opt_csv_path);
        opt_table = readtable(opt_csv_path);

        [params_pda, applied_params_list, ~] = ...
            apply_optimized_params_to_lpm(params_pda, opt_table, disease_mode);

        opt_loaded = ~isempty(applied_params_list);

        if opt_loaded
            fprintf('  Applied optimised parameters (PDA_CoA): %s\n', ...
                strjoin(applied_params_list, ', '));
        end

    else
        fprintf('  WARNING: Optimized parameter file not found. Running baseline LPM simulation.\n');
    end

    fprintf('\n');

else
    fprintf('STEP 3b: use_optimized_parameters = false — running baseline LPM without optimised params.\n\n');
end

%% =========================================================================
%  SIMULATION CONFIGURATION SUMMARY
% =========================================================================
fprintf('--- FINAL LPM SIMULATION CONFIGURATION ---\n');
if use_optimized_parameters && opt_loaded
    fprintf('  Final LPM simulation mode: optimized\n');
elseif use_optimized_parameters && ~opt_loaded
    fprintf('  Final LPM simulation mode: optimized (requested — parameter file not found; using baseline)\n');
else
    fprintf('  Final LPM simulation mode: baseline\n');
end
fprintf('  Disease mode: %s\n', disease_mode);
if opt_loaded
    fprintf('  Optimization result loaded: yes\n');
else
    fprintf('  Optimization result loaded: no\n');
end
if opt_loaded && ~isempty(applied_params_list)
    fprintf('  Applied optimized parameters: %s\n', strjoin(applied_params_list, ', '));
end
if strcmp(disease_mode, 'PDA_only')
    fprintf('  Final outputs: MAP, SV\n');
    fprintf('  No CoA module is applied for this PDA-only patient.\n');
else
    fprintf('  Final outputs: MAP, SV, CoA gradient, CoA severity\n');
end
fprintf('%s\n\n', repmat('-', 1, 44));

%% =========================================================================
%  STEP 4 — SIMULATE PDA-ONLY BASELINE
%  Always uses system_rhs_pda.m (no CoA module) regardless of disease mode.
% =========================================================================
n_warmup = 8;
n_report = 2;
if isempty(pda_fit)
    fprintf('STEP 4: Simulating PDA-only baseline...\n');
    rhs_pda = @(t, X) system_rhs_pda(t, X, params_pda);
    [t_sol_pda, X_sol_pda] = integrate_system(rhs_pda, params_pda, n_warmup, n_report);
    pda_label = 'PDA Only (Baseline)';
else
    fprintf('STEP 4: Reporting the saved PDA-only optimization simulation...\n');
    t_sol_pda = pda_fit.t_sol;
    X_sol_pda = pda_fit.X_sol;
    pda_label = 'PDA Only (Optimized)';
end
results_pda = compute_clinical_indices(t_sol_pda, X_sol_pda, params_pda, ...
                                       clinical, pda_label);
if ~isempty(pda_fit)
    agreement_error = [results_pda.model.P_ao_mean - pda_fit.P_ao_mean, ...
                       results_pda.model.SV_lv - pda_fit.SV_lv];
    if any(~isfinite(agreement_error)) || any(abs(agreement_error) > 1e-6)
        error('MAP/SV differ from the saved fit. Check compute_clinical_indices and rerun optimization.');
    end
end

%% =========================================================================
%  STEP 5 — VIRTUAL CoA SCENARIOS (PDA_CoA patients only)
%  For PDA_only patients this step is entirely skipped.
%  coa_scenarios is always initialised as an empty cell array so that
%  downstream code (plot_results, save loop) is safe regardless of mode.
% =========================================================================
coa_scenarios = {};   % Always initialise as empty cell array

if strcmp(disease_mode, 'PDA_CoA')

    fprintf('STEP 5: Select virtual CoA stenosis severities and lengths to simulate.\n');
    fprintf('  Stenosis:  e.g. [50 75 90] (%% area stenosis)\n');
    fprintf('  Length:    e.g. [3 8]  (mm) — discrete(<5mm) or long-segment(>=5mm)\n\n');

    stenosis_input = input('  CoA stenosis percentages [default: 50 75 90]: ');
    if isempty(stenosis_input)
        stenosis_input = [50, 75, 90];
        fprintf('  (Using default stenosis: [50 75 90]%%)\n');
    end

    length_input = input('  CoA length(s) in mm    [default: 3 8]:  ');
    if isempty(length_input)
        length_input = [3, 8];
        fprintf('  (Using default lengths: [3 8] mm)\n');
    end

    fprintf('\nSimulating virtual CoA scenarios...\n\n');

    n_scenarios = length(stenosis_input) * length(length_input);
    sc_count    = 0;

    for len_idx = 1:length(length_input)
        l_mm = length_input(len_idx);
        for s_idx = 1:length(stenosis_input)
            s_pct    = stenosis_input(s_idx);
            sc_count = sc_count + 1;

            if l_mm < 5
                len_label = sprintf('%.0fmm-discrete', l_mm);
            else
                len_label = sprintf('%.0fmm-longseg', l_mm);
            end
            s_label = sprintf('CoA %.0f%% | %s', s_pct, len_label);

            fprintf('--- Scenario %d/%d: %s ---\n', sc_count, n_scenarios, s_label);

            % Build CoA parameter set and simulate with PDA+CoA RHS
            params_coa_s = build_coa_params(params_pda, clinical, s_pct, l_mm);
            rhs_coa_s    = @(t, X) system_rhs_pda_coa(t, X, params_coa_s);
            [t_s, X_s]   = integrate_system(rhs_coa_s, params_coa_s, n_warmup, n_report);
            idx_s        = compute_clinical_indices(t_s, X_s, params_coa_s, clinical, s_label);

            coa_scenarios{sc_count} = struct( ...
                't_sol',   t_s,          ...
                'X_sol',   X_s,          ...
                'indices', idx_s,        ...
                'params',  params_coa_s, ...
                'label',   s_label);
        end
    end

else
    fprintf('STEP 5: PDA-only patient — skipping virtual CoA scenario simulation.\n');
    fprintf('  No CoA module is applied for this patient.\n\n');
end

%% =========================================================================
%  STEP 6 — GENERATE FIGURES
%  plot_results receives params_pda as 6th argument so it can safely
%  access state indices even when coa_scenarios is empty.
% =========================================================================
fprintf('STEP 6: Generating figures...\n');

plot_results(t_sol_pda, X_sol_pda, results_pda, coa_scenarios, ...
    clinical.patient_id, params_pda);

%% Primary LPM outputs — clinical versus simulated MAP and SV
if is_pda_only
    figure_name = 'Primary LPM Outputs MAP SV';
    fig_primary = findall(0, 'Type', 'figure', 'Name', figure_name);

    if isempty(fig_primary)
        fig_primary = figure('Name', figure_name, 'NumberTitle', 'off', ...
            'Color', 'w', 'Position', [100 100 1000 450]);
    else
        fig_primary = fig_primary(1);
        clf(fig_primary);
    end

    layout_primary = tiledlayout(fig_primary, 1, 2, ...
        'TileSpacing', 'compact', 'Padding', 'compact');
    title(layout_primary, sprintf( ...
        'Primary LPM Outputs: MAP and SV — Patient %s', clinical.patient_id), ...
        'FontWeight', 'bold', 'Interpreter', 'none');

    % Each row is [clinical, simulated].
    values_primary = [
        clinical.P_ao_mean_mmHg, results_pda.model.P_ao_mean
        clinical.SV_mL,         results_pda.model.SV_lv
    ];
    titles_primary = {'Mean Arterial Pressure', 'Stroke Volume'};
    units_primary = {'MAP [mmHg]', 'SV [mL]'};
    colors_primary = [0.85 0.33 0.10; 0.00 0.45 0.74];

    for panel = 1:2
        ax_primary = nexttile(layout_primary);
        values = values_primary(panel, :);
        bar(ax_primary, [1 2], values, 0.72, ...
            'FaceColor', colors_primary(panel, :), 'EdgeColor', 'k');

        xticks(ax_primary, [1 2]);
        xticklabels(ax_primary, {'Clinical', 'Simulated'});
        ylabel(ax_primary, units_primary{panel});
        title(ax_primary, titles_primary{panel});
        grid(ax_primary, 'on');
        box(ax_primary, 'on');

        y_top = max(values);
        ylim(ax_primary, [0, 1.18 * y_top]);
        error_pct = 100 * abs(values(2) - values(1)) / abs(values(1));
        text(ax_primary, 1.5, 1.09 * y_top, ...
            sprintf('Error: %.2f%%', error_pct), ...
            'HorizontalAlignment', 'center');
        ax_primary.Toolbar.Visible = 'off';
    end
end

if is_pda_only
    % Report lesion-specific gradients by convention for the PDA-only circuit.
    results_pda.model.DeltaP_coa_peak = 0;
    results_pda.model.DeltaP_coa_mean_sys = 0;
    results_pda.model.predicted_CoA_severity = 'No CoA';
end

%% =========================================================================
%  STEP 7 — CoA SEVERITY SUMMARY
%  The PDA-only report uses 0 mmHg by convention.
% =========================================================================
if strcmp(disease_mode, 'PDA_CoA') && ~isempty(coa_scenarios)

    fprintf('\nSTEP 7: CoA Clinical Severity Summary\n');
    fprintf('=========================================================================================\n');
    fprintf('%-26s %6s %7s %10s %11s %10s %8s %s\n', ...
        'Scenario', 'S_pct', 'L_mm', 'Category', 'dP_peak', 'dP_mean_s', 'Qcoa/Qt', 'Severity');
    fprintf('%-26s %6s %7s %10s %11s %10s %8s %s\n', ...
        '', '%', 'mm', '', 'mmHg', 'mmHg', '-', '');
    fprintf('%s\n', repmat('-', 1, 89));

    for s_idx = 1:length(coa_scenarios)
        sc  = coa_scenarios{s_idx};
        mc  = sc.indices.model;
        fprintf('%-26s %6.0f %7.1f %10s %11.1f %10.1f %8.2f %s\n', ...
            sc.label, ...
            mc.stenosis_pct, ...
            mc.coa_length_mm, ...
            mc.coa_length_category, ...
            mc.DeltaP_coa_peak, ...
            mc.DeltaP_coa_mean_sys, ...
            mc.Q_coa_fraction, ...
            upper(mc.predicted_CoA_severity));
    end

    fprintf('%s\n', repmat('=', 1, 89));
    fprintf('  Severity thresholds (ESC Ref [3]):  Mild <20 mmHg | Moderate 20-40 mmHg | Severe >40 mmHg\n');
    fprintf('  NOTE: stenosis_%% drives geometry only. Severity is reported via simulated dP_CoA.\n');
    fprintf('  NOTE: PDA (if present) may reduce dP_CoA and mask true CoA severity.\n');
    fprintf('%s\n\n', repmat('=', 1, 89));

elseif is_pda_only
    fprintf('\nSTEP 7: CoA Severity Summary\n');
    fprintf('  Category: %s\n', results_pda.model.predicted_CoA_severity);
    fprintf('  Peak CoA gradient: %.1f mmHg (reporting convention)\n', ...
        results_pda.model.DeltaP_coa_peak);
    fprintf('  Stenosis and lesion length: N/A\n\n');
end

%% =========================================================================
%  STEP 8 — PRIMARY OUTPUT TABLE
%  PDA_only patients: MAP and SV only (direct optimisation targets).
%  PDA_CoA patients:  full haemodynamic comparison including CoA columns.
% =========================================================================
m = results_pda.model;

if strcmp(disease_mode, 'PDA_only')

    fprintf('STEP 8: PRIMARY LPM OUTPUTS — PDA-ONLY PATIENT\n');
    fprintf('%s\n', repmat('-', 1, 72));
    fprintf('%-12s  %14s  %14s  %10s  %14s\n', ...
        'Target', 'Clinical', 'Simulated', 'Error', 'Percent Error');
    fprintf('%-12s  %14s  %14s  %10s  %14s\n', ...
        '', '(reference)', '(model)', '', '(%)');
    fprintf('%s\n', repmat('-', 1, 72));

    map_err = m.P_ao_mean - clinical.P_ao_mean_mmHg;
    sv_err  = m.SV_lv     - clinical.SV_mL;

    fprintf('%-12s  %14.3f  %14.3f  %10.3f  %13.2f%%\n', ...
        'MAP (mmHg)', clinical.P_ao_mean_mmHg, m.P_ao_mean, map_err, ...
        100 * abs(map_err) / clinical.P_ao_mean_mmHg);
    fprintf('%-12s  %14.3f  %14.3f  %10.3f  %13.2f%%\n', ...
        'SV (mL)', clinical.SV_mL, m.SV_lv, sv_err, ...
        100 * abs(sv_err) / clinical.SV_mL);

    fprintf('%s\n', repmat('=', 1, 72));
    fprintf('  PDA-only final LPM simulation. Primary outputs: MAP and SV.\n');
    fprintf('  No CoA module is applied for this patient.\n\n');

else

    fprintf('STEP 8: Haemodynamic comparison table\n');
    fprintf('%s\n', repmat('-', 1, 76));
    fprintf('%-26s %8s %8s %8s %10s %8s %8s\n', ...
        'Scenario', 'MAP', 'CO', 'SV', 'DeltaP_CoA', 'EF_LV', 'Qp/Qs');
    fprintf('%-26s %8s %8s %8s %10s %8s %8s\n', ...
        '', 'mmHg', 'L/min', 'mL', 'mmHg', '%', '-');
    fprintf('%s\n', repmat('-', 1, 76));

    % PDA-only baseline row — DeltaP_CoA is N/A (no CoA module in baseline)
    fprintf('%-26s %8.1f %8.2f %8.2f %10s %8.1f %8.2f\n', ...
        'PDA Only', m.P_ao_mean, m.CO_Lmin, m.SV_lv, ...
        'N/A', m.EF_lv * 100, m.Qp_Qs);

    for s_idx = 1:length(coa_scenarios)
        sc  = coa_scenarios{s_idx};
        mc  = sc.indices.model;
        fprintf('%-26s %8.1f %8.2f %8.2f %10.1f %8.1f %8.2f\n', ...
            sc.label, mc.P_ao_mean, mc.CO_Lmin, mc.SV_lv, ...
            mc.DeltaP_coa_mean, mc.EF_lv * 100, mc.Qp_Qs);
    end

    fprintf('%s\n', repmat('=', 1, 76));
    fprintf('  Clinical reference:  MAP = %.1f mmHg | SV = %.2f mL\n', ...
        clinical.P_ao_mean_mmHg, clinical.SV_mL);
    fprintf('%s\n', repmat('=', 1, 76));

end

%% =========================================================================
%  STEP 9 — SAVE RESULTS TO FILE
% =========================================================================
fprintf('STEP 9: Saving LPM results...\n');

results_dir_lpm = fullfile('results', 'lpm');
if ~exist(results_dir_lpm, 'dir')
    mkdir(results_dir_lpm);
end

patient_id_safe = strrep(clinical.patient_id, ' ', '_');

if strcmp(disease_mode, 'PDA_only')

    % --- 9a. Save PDA-only workspace ---
    mat_path_lpm = fullfile(results_dir_lpm, sprintf('lpm_results_%s.mat', patient_id_safe));
    save(mat_path_lpm, 't_sol_pda', 'X_sol_pda', 'results_pda', 'params_pda', 'clinical');
    fprintf('  Saved: %s\n', mat_path_lpm);

    % --- 9b. Save primary outputs CSV (MAP and SV only) ---
    m_out      = results_pda.model;
    map_err_o  = m_out.P_ao_mean - clinical.P_ao_mean_mmHg;
    sv_err_o   = m_out.SV_lv     - clinical.SV_mL;

    rows_out = {
        clinical.patient_id, 'MAP', clinical.P_ao_mean_mmHg, m_out.P_ao_mean, ...
            map_err_o, abs(map_err_o), 100 * abs(map_err_o) / clinical.P_ao_mean_mmHg, 'mmHg', true;
        clinical.patient_id, 'SV',  clinical.SV_mL,          m_out.SV_lv, ...
            sv_err_o,  abs(sv_err_o),  100 * abs(sv_err_o)  / clinical.SV_mL,          'mL',  true
    };

    T_lpm = cell2table(rows_out, 'VariableNames', { ...
        'PatientID', 'Metric', 'ClinicalTarget', 'SimulatedValue', ...
        'SignedError', 'AbsError', 'PercentError', 'Unit', 'IncludedInObjective'});

    csv_path_lpm = fullfile(results_dir_lpm, ...
        sprintf('lpm_pda_primary_outputs_%s.csv', patient_id_safe));
    writetable(T_lpm, csv_path_lpm);
    fprintf('  Saved: %s\n', csv_path_lpm);

else

    % --- 9a. Save full workspace (waveforms + indices for all scenarios) ---
    mat_path_lpm = fullfile(results_dir_lpm, sprintf('lpm_results_%s.mat', patient_id_safe));
    save(mat_path_lpm, ...
        't_sol_pda', 'X_sol_pda', 'results_pda', ...
        'coa_scenarios', 'params_pda', 'clinical');
    fprintf('  Saved: %s\n', mat_path_lpm);

end

% Save the same CoA summary columns for both model configurations.
if is_pda_only
    mc = results_pda.model;
    rows_cell = {clinical.patient_id, 'PDA Only', NaN, NaN, 'N/A', ...
        mc.DeltaP_coa_peak, mc.DeltaP_coa_mean_sys, NaN, ...
        mc.predicted_CoA_severity, mc.P_ao_mean, mc.CO_Lmin, ...
        mc.SV_lv, mc.EF_lv * 100, mc.Qp_Qs};
else
    rows_cell = cell(0, 14);
    for s_idx = 1:length(coa_scenarios)
        sc = coa_scenarios{s_idx};
        mc = sc.indices.model;
        rows_cell{end+1, 1} = clinical.patient_id;  %#ok<SAGROW>
        rows_cell{end, 2}   = sc.label;
        rows_cell{end, 3}   = mc.stenosis_pct;
        rows_cell{end, 4}   = mc.coa_length_mm;
        rows_cell{end, 5}   = mc.coa_length_category;
        rows_cell{end, 6}   = mc.DeltaP_coa_peak;
        rows_cell{end, 7}   = mc.DeltaP_coa_mean_sys;
        rows_cell{end, 8}   = mc.Q_coa_fraction;
        rows_cell{end, 9}   = mc.predicted_CoA_severity;
        rows_cell{end, 10}  = mc.P_ao_mean;
        rows_cell{end, 11}  = mc.CO_Lmin;
        rows_cell{end, 12}  = mc.SV_lv;
        rows_cell{end, 13}  = mc.EF_lv * 100;
        rows_cell{end, 14}  = mc.Qp_Qs;
    end
end

T_lpm = cell2table(rows_cell, 'VariableNames', { ...
    'PatientID', 'Scenario', 'Stenosis_pct', 'Length_mm', 'Length_category', ...
    'DeltaP_peak_mmHg', 'DeltaP_mean_sys_mmHg', 'Q_coa_fraction', ...
    'Predicted_severity', 'MAP_mmHg', 'CO_Lmin', 'SV_mL', 'EF_pct', 'Qp_Qs'});

csv_path_lpm = fullfile(results_dir_lpm, sprintf('lpm_coa_summary_%s.csv', patient_id_safe));
writetable(T_lpm, csv_path_lpm);
fprintf('  Saved: %s\n', csv_path_lpm);

% --- 9c. Export all open figures as PNG ---
fig_handles = findall(0, 'Type', 'figure');
for f = 1:length(fig_handles)
    fig_name = get(fig_handles(f), 'Name');
    if isempty(fig_name)
        fig_name = sprintf('figure_%d', fig_handles(f).Number);
    end
    fig_name_safe = regexprep(fig_name, '[^a-zA-Z0-9_\-]', '_');
    fig_path = fullfile(results_dir_lpm, sprintf('%s_%s.png', patient_id_safe, fig_name_safe));
    exportgraphics(fig_handles(f), fig_path, 'Resolution', 300);
    fprintf('  Saved: %s\n', fig_path);
end

fprintf('\nSimulation complete.\n');
fprintf('Results saved to: %s/\n', results_dir_lpm);