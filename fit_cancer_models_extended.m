% fit_cancer_models_extended.m
% Fit multiple tumor growth models to data using fmincon, with metrics:
%   SSE, R^2, AIC, AICc
%
% Models included:
%   1) Exponential:        dV/dt = r_exp * V
%   2) Logistic:           dV/dt = r_log * V * (1 - V/K_log)
%   3) Gompertz:           dV/dt = r_gomp * V * ln(K_gomp / V)
%   4) von Bertalanffy:    dV/dt = p_vb * V^(2/3) - q_vb * V
%   5) Richards:           dV/dt = r_rich * V * (1 - (V/K_rich)^nu_rich)
%   6) Mendelsohn:         dV/dt = a_mend * V^(b_mend)
%   7) Surface:            dV/dt = a_surf * V / (V + b_surf)^(1/3)
%   8) Peleg (Eq. 7):      Y=log10(V/V0); dY/dt = k_pel * Y^a_pel * (1 - Y/YA_pel)^b_pel
%                          dV/dt = (ln 10)*V*dY/dt
%
% Usage:
%   results = fit_cancer_models_extended('gi101a_control.xlsx');
%
% Notes:
%   - Requires Optimization Toolbox for fmincon.
%   - Uses closed-form solutions when available; otherwise ODE integration on the given t grid.


%%%% In the comand window you must enter: 
% results = fit_cancer_models_extended('gi101a_control.xlsx');


function results = fit_cancer_models_extended(excelFile)
  arguments
    excelFile (1,1) string
  end

  % ---------- Load data ----------
  T = readtable(excelFile);
  [t, Vobs] = detect_time_and_volume(T);

  t = t(:);
  Vobs = Vobs(:);

  assert(all(isfinite(t)) && all(isfinite(Vobs)), 'Non-finite data detected.');
  assert(numel(t) >= 5, 'Need at least 5 data points.');

  % Sort by time and define V0
  [t, idx] = sort(t);
  Vobs = Vobs(idx);
  t0 = t(1);
  tau = t - t0;      % shift so tau(1)=0
  V0 = Vobs(1);

  % ---------- Metrics ----------
  function [SSE, R2, AIC, AICc] = gof_stats(y, yhat, kparams)
    residuals = yhat - y;
    SSE = sum(residuals.^2);
    n = numel(y);
    SST = sum((y - mean(y)).^2);
    if SST > 0
      R2 = 1 - SSE/SST;
    else
      R2 = double(SSE < eps);
    end
    AIC  = n*log(SSE/max(n,1)) + 2*kparams;
    AICc = AIC + (2*kparams*(kparams+1))/max(n-kparams-1,1);
  end

  % ---------- Optimization options ----------
  opts = optimoptions('fmincon','Display','off','Algorithm','interior-point');

  results = table;
  row = 0;

  % Helper for adding a result row
  function add_row(modelName, paramsStruct, Vfit, kparams)
    [SSE, R2, AIC, AICc] = gof_stats(Vobs, Vfit, kparams);
    row = row + 1;
    results.Model{row,1}  = modelName;
    results.Params{row,1} = paramsStruct;
    results.SSE(row,1)    = SSE;
    results.R2(row,1)     = R2;
    results.AIC(row,1)    = AIC;
    results.AICc(row,1)   = AICc;
  end

  % ===== Common initial rates and scales =====
  % Exponential slope estimate via linear regression on log(V)
  mask = Vobs > 0;
  if sum(mask) >= 2
    p = polyfit(tau(mask), log(Vobs(mask)), 1);
    r_guess = max(1e-6, p(1));
  else
    r_guess = 0.1;
  end
  K_guess = max(max(Vobs)*1.5, V0 + 1);

  % =============================================================
  % 1) Exponential: V = V0 * exp(r*tau)
  % =============================================================
  exp_model = @(r, ttau) V0 * exp(r .* ttau);
  obj_exp = @(r) sum((exp_model(r, tau) - Vobs).^2);
  [rhat, ~] = fmincon(@(x)obj_exp(x), r_guess, [],[],[],[], 0, 10, [], opts);
  Vfit_exp = exp_model(rhat, tau);
  add_row('Exponential', struct('r_exp', rhat, 'V0', V0), Vfit_exp, 1);

  % =============================================================
  % 2) Logistic: V = K / (1 + ((K - V0)/V0)*exp(-r*tau))
  % =============================================================
  logi_model = @(rK, ttau) K_over_one_plus(V0, rK(1), rK(2), ttau);
  x0 = [r_guess, K_guess];
  lb = [0, max(Vobs)*0.9];
  ub = [10, max(Vobs)*100];
  obj_logi = @(x) sum((logi_model(x, tau) - Vobs).^2);
  x0 = min(max(x0, lb + 1e-9), ub - 1e-9);
  [xhat, ~] = fmincon(@(x)obj_logi(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_log = logi_model(xhat, tau);
  add_row('Logistic', struct('r_log', xhat(1), 'K_log', xhat(2), 'V0', V0), Vfit_log, 2);

  % =============================================================
  % 3) Gompertz: V = K * exp( ln(V0/K) * exp(-r * tau) )
  % =============================================================
  gomp_model = @(rk, ttau) gompertz_solution(V0, rk(1), rk(2), ttau);
  x0 = [max(1e-6, r_guess), max(K_guess, V0+1)];
  lb = [0, max(Vobs)*0.9];
  ub = [10, max(Vobs)*100];
  obj_gomp = @(x) sum((gomp_model(x, tau) - Vobs).^2);
  [xhat, ~] = fmincon(@(x)obj_gomp(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_gomp = gomp_model(xhat, tau);
  add_row('Gompertz', struct('r_gomp', xhat(1), 'K_gomp', xhat(2), 'V0', V0), Vfit_gomp, 2);

  % =============================================================
  % 4) von Bertalanffy:
  % Let W = V^(1/3) => dW/dt = (p/3) - (q/3) * W  (linear)
  % Solution: W(tau) = (p/q) + (W0 - p/q)*exp(-(q/3)*tau); V = W^3
  % =============================================================
  W0 = max(V0, eps)^(1/3);
  % initial guess via linear fit for W vs t
  coeffs = polyfit(tau, (Vobs).^(1/3), 1);
  q0 = max(1e-6, -3*coeffs(1));  % from slope ~ -(q/3)*(W - p/q). Approximate with small bias
  p0 = max(1e-6, q0 * max(Vobs)^(1/3)); % crude
  x0 = [p0, q0];
  lb = [0, 0];
  ub = [max(Vobs)^(1/3)*10, 10]; % generous
  vb_model = @(pq, ttau) vb_solution(V0, pq(1), pq(2), ttau);
  obj_vb = @(x) sum((vb_model(x, tau) - Vobs).^2);
  [xhat, ~] = fmincon(@(x)obj_vb(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_vb = vb_model(xhat, tau);
  add_row('von Bertalanffy', struct('p_vb', xhat(1), 'q_vb', xhat(2), 'V0', V0), Vfit_vb, 2);

  % =============================================================
  % 5) Richards (generalized logistic):
  % V(t) = K / (1 + A * exp(-r*tau))^(1/nu),
  % where A = ( (K/V0)^nu - 1 )
  % =============================================================
  rich_model = @(x, ttau) richards_solution(V0, x(1), x(2), x(3), ttau);
  x0 = [max(1e-6, r_guess), max(K_guess, V0+1), 1]; % nu=1 => logistic
  lb = [0, max(Vobs)*0.9, 0.05];
  ub = [10, max(Vobs)*100, 10];
  obj_rich = @(x) sum((rich_model(x, tau) - Vobs).^2);
  [xhat, ~] = fmincon(@(x)obj_rich(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_rich = rich_model(xhat, tau);
  add_row('Richards', struct('r_rich', xhat(1), 'K_rich', xhat(2), 'nu_rich', xhat(3), 'V0', V0), Vfit_rich, 3);

  % =============================================================
  % 6) Mendelsohn: dV/dt = a * V^b
  % Solution (b ~= 1): V = [ V0^(1-b) + a*(1-b)*tau ]^(1/(1-b))
  % If b ~ 1, falls back to exponential with r = a.
  % =============================================================
  mend_model = @(ab, ttau) mendelsohn_solution(V0, ab(1), ab(2), ttau);
  x0 = [max(1e-6, r_guess), 1];   % a ~ exp rate; b ~ 1
  lb = [0, 0]; ub = [10, 3];
  obj_mend = @(x) sum((mend_model(x, tau) - Vobs).^2);
  [xhat, ~] = fmincon(@(x)obj_mend(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_mend = mend_model(xhat, tau);
  add_row('Mendelsohn', struct('a_mend', xhat(1), 'b_mend', xhat(2), 'V0', V0), Vfit_mend, 2);

  % =============================================================
  % 7) Surface: dV/dt = a * V / (V + b)^(1/3)   (no simple closed form)
  % Integrate ODE for each parameter proposal on observed grid.
  % =============================================================
  surf_fwd = @(ab) simulate_ode(@(tt, VV) a_surf_rhs(tt, VV, ab(1), ab(2)), V0, tau);
  x0 = [max(1e-6, r_guess*max(Vobs)^(1/3)), max(V0, 1)]; % rough
  lb = [0, 0]; ub = [max(Vobs)^(1/3)*20, max(Vobs)*10];
  obj_surf = @(x) sum((surf_fwd(x) - Vobs).^2);
  x0 = min(max(x0, lb + 1e-9), ub - 1e-9);
  [xhat, ~] = fmincon(@(x)obj_surf(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_surf = surf_fwd(xhat);
  add_row('Surface', struct('a_surf', xhat(1), 'b_surf', xhat(2), 'V0', V0), Vfit_surf, 2);

  % =============================================================
  % 8) Peleg (Eq. 7):
  % Y = log10(V/V0), dY/dt = k * Y^a * (1 - Y/YA)^b
  % dV/dt = (ln 10) * V * dY/dt
  % Integrate ODE in Y then convert to V.
  % =============================================================
  peleg_fwd = @(kabY) simulate_peleg(V0, tau, kabY(1), kabY(2), kabY(3), kabY(4));
  YA0 = max( log10(max(Vobs)/max(V0,eps)), 0.1 );
  x0 = [0.1, 1, 1, YA0];
  lb = [0, 0, 0, 0.01];
  ub = [10, 5, 5, 10];
  obj_pel = @(x) sum((peleg_fwd(x) - Vobs).^2);
  [xhat, ~] = fmincon(@(x)obj_pel(x), x0, [],[],[],[], lb, ub, [], opts);
  Vfit_pel = peleg_fwd(xhat);
  add_row('Peleg', struct('k_pel', xhat(1), 'a_pel', xhat(2), 'b_pel', xhat(3), 'YA_pel', xhat(4), 'V0', V0), Vfit_pel, 4);

  % ---------- Sort by AICc and show ----------
  [~, order] = sort(results.AICc);
  results = results(order,:);

  disp('Fit results (sorted by AICc):');
  disp(results);

  % ---------- Plot ----------
  figure('Color','w'); hold on;
  plot(t, Vobs, 'o', 'MarkerSize', 6, 'DisplayName', 'Data');

  % Plot each model using stored params
  for i = 1:height(results)
    M = results.Model{i};
    P = results.Params{i};
    switch M
      case 'Exponential'
        Vfit = V0 * exp(P.r_exp * tau);
        name = sprintf('Exponential (r=%.3g)', P.r_exp);
      case 'Logistic'
        Vfit = K_over_one_plus(V0, P.r_log, P.K_log, tau);
        name = sprintf('Logistic (r=%.3g, K=%.3g)', P.r_log, P.K_log);
      case 'Gompertz'
        Vfit = gompertz_solution(V0, P.r_gomp, P.K_gomp, tau);
        name = sprintf('Gompertz (r=%.3g, K=%.3g)', P.r_gomp, P.K_gomp);
      case 'von Bertalanffy'
        Vfit = vb_solution(V0, P.p_vb, P.q_vb, tau);
        name = sprintf('von Bertalanffy (p=%.3g, q=%.3g)', P.p_vb, P.q_vb);
      case 'Richards'
        Vfit = richards_solution(V0, P.r_rich, P.K_rich, P.nu_rich, tau);
        name = sprintf('Richards (r=%.3g, K=%.3g, nu=%.3g)', P.r_rich, P.K_rich, P.nu_rich);
      case 'Mendelsohn'
        Vfit = mendelsohn_solution(V0, P.a_mend, P.b_mend, tau);
        name = sprintf('Mendelsohn (a=%.3g, b=%.3g)', P.a_mend, P.b_mend);
      case 'Surface'
        Vfit = simulate_ode(@(tt, VV) a_surf_rhs(tt, VV, P.a_surf, P.b_surf), V0, tau);
        name = sprintf('Surface (a=%.3g, b=%.3g)', P.a_surf, P.b_surf);
      case 'Peleg'
        Vfit = simulate_peleg(V0, tau, P.k_pel, P.a_pel, P.b_pel, P.YA_pel);
        name = sprintf('Peleg (k=%.3g, a=%.3g, b=%.3g, YA=%.3g)', P.k_pel, P.a_pel, P.b_pel, P.YA_pel);
    end
    plot(t, Vfit, '-', 'LineWidth', 1.5, 'DisplayName', name);
  end

  xlabel('Time (days)'); ylabel('Tumor volume (mm^3)');
  legend('Location','best'); box on; grid on;
  title('Tumor Growth Model Fits');

display('Gompertz Paramter Values')
gom = results.Params{strcmp(results.Model,'Gompertz')};
rg = gom.r_gomp
Kg = gom.K_gomp
display('------------------------')


display('von Bertalanffy Paramter Values')
vb = results.Params{strcmp(results.Model,'von Bertalanffy')};
p = vb.p_vb;
q = vb.q_vb;
display('------------------------')



display('Richards Paramter Values')
ric = results.Params{strcmp(results.Model,'Richards')};
rr = ric.r_rich
Kr = ric.K_rich
nur = ric.nu_rich
display('------------------------')


display('Mendelson Paramter Values')
men = results.Params{strcmp(results.Model,'Mendelsohn')};
a = men.a_mend
b = men.b_mend
display('------------------------')



display('Surface Paramter Values')
surf = results.Params{strcmp(results.Model,'Surface')};
as = surf.a_surf
bs = surf.b_surf
display('------------------------')


display('Peleg Paramter Values')
pel = results.Params{strcmp(results.Model,'Peleg')};
k  = pel.k_pel
a  = pel.a_pel
b  = pel.b_pel
YA = pel.YA_pel
display('------------------------')


end

% ================= Helper functions =================

function [t, V] = detect_time_and_volume(T)
  names = lower(string(T.Properties.VariableNames));
  tIdx = find(names == "day" | names == "time" | names == "t", 1, 'first');
  vIdx = find(names == "volume_mm3" | names == "volume" | names == "v", 1, 'first');
  if ~isempty(tIdx) && ~isempty(vIdx)
    t = T{:, tIdx}; V = T{:, vIdx};
  else
    numCols = find(varfun(@(x) isnumeric(x) || islogical(x), T, 'OutputFormat','uniform'));
    assert(numel(numCols) >= 2, 'Could not find two numeric columns for time and volume.');
    t = T{:, numCols(1)}; V = T{:, numCols(2)};
  end
end

% Logistic closed-form
function Vt = K_over_one_plus(V0, r, K, tau)
  K = max(K, V0 + eps);
  Vt = K ./ (1 + ((K - V0)/max(V0,eps)).*exp(-r.*tau));
end

% Gompertz closed-form
function Vt = gompertz_solution(V0, r, K, tau)
  K = max(K, V0 + eps);
  Vt = K .* exp( log(max(V0,eps)/K) .* exp(-r .* tau) );
end

% von Bertalanffy closed-form via W = V^(1/3)
function Vt = vb_solution(V0, p, q, tau)
  W0 = max(V0, eps)^(1/3);
  Wt = (p/max(q,eps)) + (W0 - p/max(q,eps)).*exp(-(q/3).*tau);
  Vt = max(Wt, 0).^3;
end

% Richards (generalized logistic) closed-form
function Vt = richards_solution(V0, r, K, nu, tau)
  K = max(K, V0 + eps);
  nu = max(nu, 1e-6);
  A = ( (K/max(V0,eps))^nu - 1 );
  Vt = K ./ (1 + A.*exp(-r.*tau)).^(1/nu);
end

% Mendelsohn closed-form with b~=1, exp for b≈1
function Vt = mendelsohn_solution(V0, a, b, tau)
  if abs(b - 1) < 1e-3
    Vt = V0 .* exp(a .* tau);
  else
    pow = 1 - b;
    base = max(V0, eps)^pow + a*pow.*tau;
    Vt = max(base, eps).^(1/pow);
  end
end

% Surface RHS for ODE
function dV = a_surf_rhs(~, V, a, b)
  dV = a .* V ./ max(V + b, eps).^(1/3);
end

% Generic ODE simulator on observation grid (tau vector)
function Vfit = simulate_ode(rhs, V0, tau)
  Vfit = zeros(size(tau));
  Vfit(1) = V0;
  if numel(tau) == 1
    return;
  end
  for i = 2:numel(tau)
    % Integrate from tau(i-1) to tau(i)
    [~, Vseg] = ode45(rhs, [tau(i-1), tau(i)], Vfit(i-1));
    Vfit(i) = Vseg(end);
  end
end

% Peleg forward simulation: integrate Y then convert back to V
function Vfit = simulate_peleg(V0, tau, k, a, b, YA)
  rhsY = @(~, Y) k .* max(Y,0).^a .* (1 - Y/max(YA,eps)).^b;
  Yfit = zeros(size(tau));
  Yfit(1) = 0; % Y = log10(V/V0), so Y(0)=0
  if numel(tau) > 1
    for i = 2:numel(tau)
      [~, Yseg] = ode45(rhsY, [tau(i-1), tau(i)], Yfit(i-1));
      Yfit(i) = Yseg(end);
    end
  end
  Vfit = V0 .* 10.^Yfit;
end
