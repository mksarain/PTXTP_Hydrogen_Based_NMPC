function Ptrack = Ptrack_24h(t)
% - Repeats daily using mod(t,86400)
% - ZOH output by quantizing time to Ts (piecewise-constant)
%
% Tune the parameters in the "EDIT HERE" section to match your desired shape.

% ---- EDIT HERE (main knobs) ----
Ts = 20;            % [s] profile update step (set equal to MPC Ts)
T  = 86400;         % [s] 24h

P0   = 50e3;        % [W] base level (~50 kW)

A1   = 78e3;        % [W] morning peak height (raises to ~125-130 kW)
t1   = 30e3;        % [s] morning peak time  (your plot peak ~30e3)
w1   = 6.5e3;       % [s] morning peak width

A2   = 50e3;        % [W] midday dip depth (subtracts; creates valley)
t2   = 49e3;        % [s] dip time (~49-50e3 in your plot)
w2   = 9.0e3;       % [s] dip width

A3   = 38e3;        % [W] evening peak height (~85-95 kW)
t3   = 67e3;        % [s] evening peak time (~67e3 in your plot)
w3   = 4.5e3;       % [s] evening peak width

Atail = 22e3;       % [W] evening tail lift (slow decay after peak)
ttail = 73e3;       % [s] tail center
wtail = 13e3;       % [s] tail width

% Small deterministic ripple (optional, keep small for MPC)
Arip = 1.0e3;       % [W]
Trip = 5400;        % [s] ripple period (e.g., 1.5h)

% ---- Robust scalar time handling ----
t = double(t);
t = t(1);

% ---- Daily wrap ----
tau = mod(t, T);

% ---- ZOH quantization (piecewise constant) ----
tauq = Ts * floor(tau / Ts);

% ---- Build profile (analytic, no arrays) ----
g1 = exp(-0.5*((tauq - t1)/w1)^2);        % morning bump
g2 = exp(-0.5*((tauq - t2)/w2)^2);        % midday dip
g3 = exp(-0.5*((tauq - t3)/w3)^2);        % evening bump
g4 = exp(-0.5*((tauq - ttail)/wtail)^2);  % tail bump

rip = Arip * sin(2*pi*tauq/Trip);

Ptrack = P0 + A1*g1 - A2*g2 + A3*g3 + Atail*g4 + rip;

end
