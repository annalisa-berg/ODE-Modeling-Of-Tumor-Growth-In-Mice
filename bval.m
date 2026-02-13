function b_val = bval(t, b1, b2, N_cycles, tau_on, tau_pac, tau_i_single_cycle)
% b(t) with persistent (decaying) effect after each dose.
% - Keeps your 21-day cycles and 30-min infusion times.
% - Does NOT change tau_on or tau_pac; persistence is via alpha_*.
%
% Inputs (same as your call signature):
%   b1: AC potency at administration time
%   b2: PAC potency at administration time
%   N_cycles: number of cycles (therapy off after this)
%   tau_on, tau_pac: kept for compatibility (not used to extend effect)
%   tau_i_single_cycle: PAC days in a cycle, e.g., [0 8 15]
%
% Tunable persistence (set in this file or pass as globals if you prefer):
alpha_AC  = 0.06;  % 1/day  (half-life ~ 11.6 days)
alpha_PAC = 0.08;  % 1/day  (half-life ~ 8.7 days)

cycle_period = 21;
current_cycle = floor(t / cycle_period);

% If beyond all cycles, no new doses; only residual tails from earlier doses.
% We'll sum all prior dose contributions up to min(current_cycle, N_cycles-1).

% Build list of AC dose times (day 0 each cycle)
AC_times = (0:(N_cycles-1)) * cycle_period;

% Build list of PAC dose times (days 0,8,15 each cycle)
PAC_times = [];
for c = 0:(N_cycles-1)
    PAC_times = [PAC_times, c*cycle_period + tau_i_single_cycle]; %#ok<AGROW>
end

% Sum decaying tails from any past doses
b_AC  = 0;
b_PAC = 0;

% AC contributions
for ti = AC_times
    if t >= ti
        b_AC = b_AC + b1 * exp(-alpha_AC * (t - ti));
    end
end

% PAC contributions
for tj = PAC_times
    if t >= tj
        b_PAC = b_PAC + b2 * exp(-alpha_PAC * (t - tj));
    end
end

% Total (capped to [0,1])
b_val = min(1, max(0, b_AC + b_PAC));
end
