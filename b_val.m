function b_out = bval(t, b, N_cycles, tau_on, T, alpha)
% b(t): periodic chemotherapy with exponential decay (single potency)
%
% Inputs:
%   t         - time (days)
%   b         - max fractional inhibition at start of cycle (0..1)
%   N_cycles  - total number of chemo cycles
%   tau_on    - active window (days)
%   T         - cycle length (days)
%   alpha     - decay rate (1/day), controls how long the effect persists
%
% Example: alpha = 0.1 → half-life ≈ 6.93 days
%          alpha = 0.05 → half-life ≈ 13.9 days

    n = floor(t / T);             % which cycle
    if n >= N_cycles
        b_out = 0;                % treatment off after N_cycles
        return;
    end

    tau = t - n*T;                % time within current cycle

    % Drug is administered at start of cycle, remains active, then decays
    if tau >= 0
        if tau < tau_on
            % infusion/on-phase (constant potency)
            b_out = b;
        else
            % off-phase: exponential washout
            b_out = b * exp(-alpha * (tau - tau_on));
        end
    else
        b_out = 0;
    end
end
