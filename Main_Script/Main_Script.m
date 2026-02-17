%% NMPC (Reduced Model, 6 states) - Track currents y=[iD;iE]
clear; clc; close all;
addpath(genpath(pwd)); rehash;

mdl = 'Simulink_Model';

nx = 6;
ny = 2;   % outputs y = [i_D; i_E] (Amps)

% ---- NO MDs (u2,u3 fixed constants inside wrapper)
nlobj = nlmpc(nx, ny, 'MV',[1 2]);

Ts = 20;
nlobj.Ts = Ts;
nlobj.PredictionHorizon = 5;
nlobj.ControlHorizon    = 2;

% ---- state names
nlobj.States(1).Name = 'i_lfil3';
nlobj.States(2).Name = 'v_D';
nlobj.States(3).Name = 'i_D';
nlobj.States(4).Name = 'm_H2_tank';
nlobj.States(5).Name = 'v_act';
nlobj.States(6).Name = 'i_E';

% ---- MV bounds
nlobj.MV(1).Name = 'iD_ref';
nlobj.MV(2).Name = 'iE_ref';
nlobj.MV(1).Min  = 0;  nlobj.MV(1).Max = 300;
nlobj.MV(2).Min  = 0;  nlobj.MV(2).Max = 300;

% MV rate limits (A/S Simulink rate limiters)
nlobj.MV(1).RateMin = -120;  nlobj.MV(1).RateMax = 60;   % A/s*Ts 
nlobj.MV(2).RateMin = -120;  nlobj.MV(2).RateMax = 60;   % A/s*Ts

% ---- CONTINUOUS-TIME prediction model
nlobj.Model.IsContinuousTime = true;

% f(x,u) wrapper (constant d=[0.5;0.5])
nlobj.Model.StateFcn  = @HEPS_stateFcn_constD;

% IMPORTANT: MPC output is now currents from states
nlobj.Model.OutputFcn = @HEPS_outputFcn_iDidE;

% ---- Custom cost + constraints 
nlobj.Optimization.CustomCostFcn       = @HEPS_costFcn;
nlobj.Optimization.ReplaceStandardCost = true;
nlobj.Optimization.CustomIneqConFcn    = @HEPS_ineqConFcn;

% ---- Solver options
nlobj.Optimization.UseSuboptimalSolution = true;
nlobj.Optimization.SolverOptions = optimoptions('fmincon', ...
    'Display','none', ...
    'FiniteDifferenceType','forward', ...
    'FiniteDifferenceStepSize',0.5, ...
    'MaxIterations',40);

% ---- Initial conditions
x0 = zeros(nx,1);
x0(4) = 8e6;          % tank scale

Vgrid = 440;
x0(2) = 0.5 * Vgrid;  

mv0 = [0;0];

% ---- Validate
validateFcns(nlobj, x0, mv0);

assignin('base','nlobj', nlobj);
assignin('base','Ts', Ts);
assignin('base','x0', x0);

open_system(mdl);
set_param(mdl,'SimulationCommand','start');

%% ============================================================
% Local functions
% ============================================================

function xdot = HEPS_stateFcn_constD(x, u)
    d = [0.5; 0.5];  % u2,u3 constants
    [xdot, ~] = HEPS_ct_plant(0, x, u(1), u(2), d);
    xdot = reshape(xdot,6,1);
end

function y = HEPS_outputFcn_iDidE(x, u) %#ok<INUSD>
% y = [i_D; i_E]
    x = reshape(x,6,1);
    iD = x(3);
    iE = x(6);

    if ~isfinite(iD), iD = 0; end
    if ~isfinite(iE), iE = 0; end

    y = [iD; iE];
end
