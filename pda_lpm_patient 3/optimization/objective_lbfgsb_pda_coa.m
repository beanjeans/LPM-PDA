function [J, sim_outputs] = objective_lbfgsb_pda_coa(x_opt, opt_config)
% OBJECTIVE_LBFGSB_PDA_COA
% -----------------------------------------------------------------------
% Objective function for bounded quasi-Newton (L-BFGS-B-style) optimization
% of the PDA-CoA Lumped Parameter Model.
%
% Evaluates a weighted, normalized least-squares error between the
% model-simulated haemodynamic quantities and the patient's clinical
% measurements:
%
%   J = Σ  w_i × ( (sim_i − clin_i) / clin_i )²
%
% The function is designed to be passed to fmincon (MATLAB's built-in
% bounded quasi-Newton solver, which uses an L-BFGS-B-style algorithm
% when called with bounds and the 'quasi-newton' sub-problem solver).
%
% INPUTS:
%   x_opt       - (D_opt × 1) vector of current parameter values,
%                 in the order defined by opt_config.param_names
%   opt_config  - struct with all fixed optimization settings:
%       .param_names    — cell array of optimized parameter names
%       .param_lb       — lower bounds (same order as param_names)
%       .param_ub       — upper bounds
%       .fixed_params   — params struct with non-optimized fields fixed
%       .clinical       — clinical measurement struct
%       .stenosis_pct   — CoA stenosis [%] (optimized if in param_names)
%       .coa_length_mm  — CoA length   [mm] (optimized if in param_names)
%       .weights        — struct of objective weights (w_MAP, w_SBP, etc.)
%       .n_warmup       — ODE warm-up cycles
%       .n_report       — ODE reporting cycles
%       .penalty        — large value returned on solver failure
%
% OUTPUTS:
%   J           - scalar objective value (≥ 0)
%   sim_outputs - struct of simulated quantities (empty on failure)
%
% REFERENCES:
%   [1] Nocedal J & Wright SJ (2006). Numerical Optimization, 2nd ed.
%       Springer. Chapter 7 (L-BFGS).
%   [2] Ortiz-Rangel et al. (2022). Biomed Signal Process Control 71:103151.
%
% AUTHOR:   Optimization Extension — Cardiovascular Simulation Team
% DATE:     2025-01-01
% VERSION:  1.0
% -----------------------------------------------------------------------

%% 1. Unpack current parameter vector into the params struct
% -----------------------------------------------------------------------
params = opt_config.fixed_params;           % Start from fixed baseline
clinical = opt_config.clinical;
w = opt_config.weights;

% Defaults for CoA geometry (may be overridden below)
stenosis_pct  = opt_config.stenosis_pct;
coa_length_mm = opt_config.coa_length_mm;

R_total = params.R_ao + params.R_systemic;
arterial_fraction = params.R_ao / R_total;

% Apply each optimized parameter to the struct
for k = 1:length(opt_config.param_names)
    pname = opt_config.param_names{k};
    val   = x_opt(k);

    switch pname
        case 'R_systemic'
            params.R_systemic = val;
        case 'C_sys'
            params.C_sys = val;
        case 'R_total'
            R_total = val;
        case 'arterial_fraction'
            arterial_fraction = val;
        case 'Emax_lv'
            params.Emax_lv = val;
            params.Emin_lv = val * 0.05;   % Maintain 5% diastolic ratio
            params.Emax_rv = val * 0.5;    % RV ≈ 50% LV (neonatal reference)
            params.Emin_rv = params.Emin_lv;
        case 'stenosis_pct'
            stenosis_pct = val;
        case 'coa_length_mm'
            coa_length_mm = val;
        case 'R_shunt_pda'
            params.R_shunt_pda = val;
        case 'C_ao'
            params.C_ao = val;
        case 'R_pa'
            params.R_pa       = val;
            params.R_pv_veins = val;
        otherwise
            % Unknown parameter name — silently ignore (safety)
    end
end

if ismember('R_total', opt_config.param_names)
    params.R_ao = arterial_fraction * R_total;
    params.R_systemic = (1 - arterial_fraction) * R_total;
end

%% 2. Physical validity guard
% -----------------------------------------------------------------------
% Return heavy penalty if any parameter reaches a non-physical state.
% This prevents the solver from exploring negative resistance/compliance.
if params.R_systemic  <= 0 || params.C_sys      <= 0 || ...
   params.Emax_lv     <= 0 || params.C_ao       <= 0 || ...
   params.R_pa        <= 0 || params.R_shunt_pda <= 0 || ...
   stenosis_pct       <= 0 || stenosis_pct       >= 100 || ...
   coa_length_mm      <= 0
    J          = opt_config.penalty;
    sim_outputs = [];
    return;
end

%% 3. Build CoA parameter struct (calls existing, unmodified function)
% -----------------------------------------------------------------------
try
    % Suppress console output from build_coa_params during iteration
    evalc('params_coa = build_coa_params(params, clinical, stenosis_pct, coa_length_mm);');
catch ME
    % build_coa_params validation failed (e.g., stenosis out of range)
    J          = opt_config.penalty;
    sim_outputs = [];
    return;
end

%% 4. Integrate ODE system (calls existing, unmodified solver)
% -----------------------------------------------------------------------
try
    rhs = @(t, X) system_rhs_pda_coa(t, X, params_coa);

    solver_opts = odeset( ...
        'RelTol',  1e-5, ...
        'AbsTol',  1e-7, ...
        'MaxStep', params_coa.T_cardiac / 50);

    T_cyc  = params_coa.T_cardiac;
    tspan  = [0, (opt_config.n_warmup + opt_config.n_report) * T_cyc];

    [t_full, X_full] = ode15s(rhs, tspan, params_coa.X0, solver_opts);

    % Extract steady-state reporting window
    t_start_report = opt_config.n_warmup * T_cyc;
    mask   = t_full >= t_start_report;
    t_sol  = t_full(mask);
    X_sol  = X_full(mask, :);

    % Safety check: need enough time points for meaningful statistics
    if length(t_sol) < 10
        J          = opt_config.penalty;
        sim_outputs = [];
        return;
    end

catch ME
    % ODE solver diverged / failed
    J          = opt_config.penalty;
    sim_outputs = [];
    return;
end

%% 5. Compute clinical indices (calls existing, unmodified function)
% -----------------------------------------------------------------------
try
    evalc('indices = compute_clinical_indices(t_sol, X_sol, params_coa, clinical, ''OPT'');');
catch ME
    J          = opt_config.penalty;
    sim_outputs = [];
    return;
end

m = indices.model;   % Shorthand to simulated model outputs

%% 6. Compute weighted normalized least-squares objective
% -----------------------------------------------------------------------
% J = Σ  w_i × ( (sim_i − clin_i) / max(|clin_i|, ref_min) )²
%
% For Patient 3, the active terms include the systemic pressure waveform,
% SV, PDA gradient and the measured CoA peak gradient.
% All other weights are set to 0 in the optimization configuration.
% Each term is guarded: weight > 0, clinical target finite and positive,
% simulated value finite.

J = 0;
objective_breakdown = struct();

% --- Mean Arterial Pressure ---
if isfield(w, 'MAP') && w.MAP > 0 && ...
   isfield(clinical, 'P_ao_mean_mmHg') && isfinite(clinical.P_ao_mean_mmHg) && ...
   clinical.P_ao_mean_mmHg > 0 && isfinite(m.P_ao_mean)
    ref = max(abs(clinical.P_ao_mean_mmHg), 1.0);
    err_MAP = (m.P_ao_mean - clinical.P_ao_mean_mmHg) / ref;
    contrib_MAP = w.MAP * err_MAP^2;
    J = J + contrib_MAP;
    objective_breakdown.MAP.error                = err_MAP;
    objective_breakdown.MAP.weighted_contribution = contrib_MAP;
end

% --- Stroke Volume ---
if isfield(w, 'SV') && w.SV > 0 && ...
   isfield(clinical, 'SV_mL') && isfinite(clinical.SV_mL) && ...
   clinical.SV_mL > 0 && isfinite(m.SV_lv)
    ref = max(abs(clinical.SV_mL), 0.1);
    err_SV = (m.SV_lv - clinical.SV_mL) / ref;
    contrib_SV = w.SV * err_SV^2;
    J = J + contrib_SV;
    objective_breakdown.SV.error                = err_SV;
    objective_breakdown.SV.weighted_contribution = contrib_SV;
end

% Primary clinical acceptability barrier. A solution with a low aggregate
% objective but >10% MAP or SV error is not an acceptable calibration.
if isfield(w, 'primary_barrier') && w.primary_barrier > 0
    barrier = 0;
    if exist('err_MAP', 'var') && abs(err_MAP) > 0.10
        barrier = barrier + w.primary_barrier * (abs(err_MAP)-0.10)^2;
    end
    if exist('err_SV', 'var') && abs(err_SV) > 0.10
        barrier = barrier + w.primary_barrier * (abs(err_SV)-0.10)^2;
    end
    J = J + barrier;
    objective_breakdown.primary_barrier.weighted_contribution = barrier;
end

% --- CoA Pressure Gradient — measured peak target ---
% P03 has a measured Doppler CoA gradient (4.9 mmHg). Fit that value
% directly; a broad mild-zone penalty would make stenosis non-identifiable.
if isfield(w, 'dP_CoA_peak') && w.dP_CoA_peak > 0 && ...
   isfield(clinical, 'dP_coa_mmHg') && isfinite(clinical.dP_coa_mmHg) && ...
   clinical.dP_coa_mmHg > 0 && ...
   isfield(m, 'DeltaP_coa_peak') && isfinite(m.DeltaP_coa_peak)

    sim_dP    = m.DeltaP_coa_peak;
    target_dP = clinical.dP_coa_mmHg;
    err_dP_CoA     = (sim_dP - target_dP) / max(abs(target_dP), 1.0);
    contrib_dP_CoA = w.dP_CoA_peak * err_dP_CoA^2;

    J = J + contrib_dP_CoA;

    objective_breakdown.dP_CoA_peak.simulated              = sim_dP;
    objective_breakdown.dP_CoA_peak.target                 = target_dP;
    objective_breakdown.dP_CoA_peak.error_used_in_objective = err_dP_CoA;
    objective_breakdown.dP_CoA_peak.weighted_contribution  = contrib_dP_CoA;
    objective_breakdown.dP_CoA_peak.penalty_mode           = 'measured_target';
end

% --- Systolic blood pressure ---
if isfield(w, 'SBP') && w.SBP > 0 && ...
   isfield(clinical, 'P_ao_sys_mmHg') && isfinite(clinical.P_ao_sys_mmHg) && ...
   clinical.P_ao_sys_mmHg > 0 && isfinite(m.P_ao_sys)
    ref = max(abs(clinical.P_ao_sys_mmHg), 1.0);
    err_SBP = (m.P_ao_sys - clinical.P_ao_sys_mmHg) / ref;
    contribution = w.SBP * err_SBP^2;
    J = J + contribution;
    objective_breakdown.SBP.weighted_contribution = contribution;
end

% --- Diastolic blood pressure ---
if isfield(w, 'DBP') && w.DBP > 0 && ...
   isfield(clinical, 'P_ao_dia_mmHg') && isfinite(clinical.P_ao_dia_mmHg) && ...
   clinical.P_ao_dia_mmHg > 0 && isfinite(m.P_ao_dia)
    ref = max(abs(clinical.P_ao_dia_mmHg), 1.0);
    err_DBP = (m.P_ao_dia - clinical.P_ao_dia_mmHg) / ref;
    contribution = w.DBP * err_DBP^2;
    J = J + contribution;
    objective_breakdown.DBP.weighted_contribution = contribution;
end

% --- Pulse pressure (derived; normally zero-weight to avoid duplication) ---
if isfield(w, 'PP') && w.PP > 0
    clin_PP = clinical.P_ao_sys_mmHg - clinical.P_ao_dia_mmHg;
    sim_PP  = m.P_ao_pp;
    if clin_PP > 0 && isfinite(sim_PP)
        ref = max(abs(clin_PP), 1.0);
        err_PP = (sim_PP - clin_PP) / ref;
        J = J + w.PP * err_PP^2;
    end
end

% --- PDA peak pressure gradient (distal aorta to PA) ---
if isfield(w, 'dP_PDA') && w.dP_PDA > 0 && ...
   isfield(clinical, 'dP_pda_mmHg') && isfinite(clinical.dP_pda_mmHg) && ...
   clinical.dP_pda_mmHg > 0
    Pao_dist_wave = X_sol(:, params_coa.idx.P_ao_dist);
    Ppa_wave      = X_sol(:, params_coa.idx.P_pa);
    sim_dP_pda = max(Pao_dist_wave - Ppa_wave);
    if isfinite(sim_dP_pda)
        ref = max(abs(clinical.dP_pda_mmHg), 1.0);
        err_dP_PDA = (sim_dP_pda - clinical.dP_pda_mmHg) / ref;
        contribution = w.dP_PDA * err_dP_PDA^2;
        J = J + contribution;
        objective_breakdown.dP_PDA.weighted_contribution = contribution;
    end
end

% --- Legacy dP_CoA field (zero-weight; kept for backward compatibility) ---
if isfield(w, 'dP_CoA') && w.dP_CoA > 0 && ...
   isfield(clinical, 'dP_coa_mmHg') && isfinite(clinical.dP_coa_mmHg) && ...
   clinical.dP_coa_mmHg > 0 && isfinite(m.DeltaP_coa_peak)
    ref = max(abs(clinical.dP_coa_mmHg), 1.0);
    err_dP_CoA_leg = (m.DeltaP_coa_peak - clinical.dP_coa_mmHg) / ref;
    J = J + w.dP_CoA * err_dP_CoA_leg^2;
end

% --- Weak parameter prior for practical identifiability ---
if isfield(w, 'parameter_prior') && w.parameter_prior > 0 && ...
        isfield(opt_config, 'x_reference') && isfield(opt_config, 'lb') && isfield(opt_config, 'ub')
    scale = max(opt_config.ub(:) - opt_config.lb(:), eps);
    prior_error = (x_opt(:) - opt_config.x_reference(:)) ./ scale;
    contribution = w.parameter_prior * mean(prior_error.^2);
    J = J + contribution;
    objective_breakdown.parameter_prior.weighted_contribution = contribution;
end

objective_breakdown.total = J;

%% 7. Pack simulated outputs for caller inspection
% -----------------------------------------------------------------------
sim_outputs.P_ao_mean        = m.P_ao_mean;
sim_outputs.P_ao_sys         = m.P_ao_sys;
sim_outputs.P_ao_dia         = m.P_ao_dia;
sim_outputs.PP               = m.P_ao_pp;
sim_outputs.P_pa_mean        = m.P_pa_mean;
sim_outputs.SV_lv            = m.SV_lv;
sim_outputs.CO_Lmin          = m.CO_Lmin;
sim_outputs.EF_lv            = m.EF_lv;
sim_outputs.DeltaP_coa_peak       = m.DeltaP_coa_peak;
sim_outputs.DeltaP_coa_mean_sys   = m.DeltaP_coa_mean_sys;
sim_outputs.P_ao_proximal_mean    = m.P_ao_proximal_mean;
sim_outputs.P_ao_distal_mean      = m.P_ao_distal_mean;
sim_outputs.dP_PDA_peak           = max(X_sol(:, params_coa.idx.P_ao_dist) - X_sol(:, params_coa.idx.P_pa));
sim_outputs.Q_coa_fraction        = m.Q_coa_fraction;
sim_outputs.predicted_CoA_severity= m.predicted_CoA_severity;
sim_outputs.pda_modifier_note     = m.pda_modifier_note;
sim_outputs.J                     = J;
sim_outputs.objective_breakdown   = objective_breakdown;
sim_outputs.t_sol  = t_sol;
sim_outputs.X_sol  = X_sol;
sim_outputs.params = params_coa;
sim_outputs.stenosis_pct = stenosis_pct;
sim_outputs.coa_length_mm = coa_length_mm;

end
