function [xdot, aux] = HEPS_ct_plant(t, x, iD_ref, iE_ref, d)
%#codegen
% Reduced CT plant (6 states), Constant MDs only [u2; u3]
% States:
%   x = [ i_lfil3; v_D; i_D; m_tank; v_act; i_E ]
% Outputs:
%   xdot(6x1)
%   aux(6x1) = [Pabs; Pdel; Ptrack; Pgrid; mH2_in; mH2_out]

    persistent P
    if isempty(P)
        P = defaultP_red();
    end

    % --- shape ---
    x = reshape(x, 6, 1);
    d = reshape(d, 2, 1);

    % --- replace nonfinite ---
    bx = ~isfinite(x); if any(bx), x(bx) = 0; end
    if any(~isfinite(d)), d(~isfinite(d)) = 0; end

    % --- clamp duties --- gets used when  non constant mds
    d  = min(max(d,0),1);
    u2 = d(1);

    Vgrid = P.V_grid;

    % --- states ---
    i_lfil3 = x(1);
    v_D     = x(2);
    i_D     = x(3);
    m_tank  = x(4);
    v_act   = x(5);
    i_E     = x(6);

    % --- clamp refs and key states ---
    iD_ref = min(max(iD_ref, 0), P.Imax);
    iE_ref = min(max(iE_ref, 0), P.Imax);

    i_D    = min(max(i_D, 0), P.Imax);
    i_E    = min(max(i_E, 0), P.Imax);
    m_tank = max(m_tank, 0);

    xdot = zeros(6,1);

    % ------------------------------------------------------------
    % (1) Filter / DC link pair
    % ------------------------------------------------------------
    xdot(1) = (u2*Vgrid - v_D) / max(P.l_fil_3, 1e-12);
    xdot(2) = (i_lfil3 - i_D)  / max(P.c_fil_3, 1e-12);

    % ------------------------------------------------------------
    % (2) i_D tracks iD_ref (logic mode)
    % ------------------------------------------------------------
    xdot(3) = (iD_ref - i_D) / max(P.tauD, 1e-6);

    % ------------------------------------------------------------
    % (3) Tank mass (simple) with SMOOTH availability gate
    % ------------------------------------------------------------
    % smooth gate gH2 in [0..1] (avoid discontinuity for NMPC gradients)
    gH2 = m_tank / (m_tank + P.m_eps);
    gH2 = min(max(gH2,0),1);

    mH2_in  = P.kEL * i_D;
    mH2_out = P.kFC * i_E * gH2;

    xdot(4) = mH2_in - mH2_out;

    % ------------------------------------------------------------
    % (4) Activation voltage (kept)
    % ------------------------------------------------------------
    xdot(5) = ( i_E - (v_act/max(P.r_act,1e-12)) ) / max(P.c_act, 1e-12);

    % ------------------------------------------------------------
    % (5) i_E tracks iE_ref (logic mode) + empty-tank decay
    % ------------------------------------------------------------
    xdot(6) = (iE_ref - i_E) / max(P.tauE, 1e-6);

    % when tank is empty (gH2 ~ 0), force i_E down
    xdot(6) = xdot(6) - (1 - gH2) * (i_E / max(P.tauEmpty, 1e-6));

    % ------------------------------------------------------------
    % Aux (for plotting)
    % ------------------------------------------------------------
    Ptrack = Ptrack_24h(t);
    if ~isfinite(Ptrack) || ~isreal(Ptrack), Ptrack = 0; end
    Ptrack = max(Ptrack, 0);

    Pabs  = Vgrid * i_D;
    Pdel  = Vgrid * i_E;
    Pgrid = Pabs - Pdel;

    aux = [Pabs; Pdel; Ptrack; Pgrid; mH2_in; mH2_out];

    
end

% ======================================================================
function P = defaultP_red()
    dyn = 1e5;

    l_fil_3 = dyn*3.5e-3;
    c_fil_3 = dyn*6800e-6;

    V_grid  = 440;

    % Hydrogen mapping
    M = 2.016e-3; N = 1; eta = 0.97; F = 96500;
    kEL = eta*(M*N)/(2*F);
    kFC = (M)/(2*F);

    c_act = dyn*0.02;
    r_act = 0.18;

    tauD     = 20;      % i_D tracking same as Ts
    tauE     = 20;       % i_E tracking (make smaller for faster response) same as Ts
    tauEmpty = 60;       % decay i_E when tank empty 3*Ts

    Imax = 300;

    % Smooth gate parameter (must be >0)
    % If tank initial mass is huge (e.g., 8e6), set m_eps bigger (e.g., 1e3)
    m_eps = 1e3;

    P = struct( ...
        'l_fil_3',l_fil_3, ...
        'c_fil_3',c_fil_3, ...
        'V_grid',V_grid, ...
        'kEL',kEL,'kFC',kFC, ...
        'c_act',c_act,'r_act',r_act, ...
        'tauD',tauD, ...
        'tauE',tauE, ...
        'tauEmpty',tauEmpty, ...
        'm_eps',m_eps, ...
        'Imax',Imax ...
    );
end
