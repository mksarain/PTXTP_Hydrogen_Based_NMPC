function J = HEPS_costFcn(X, U, e, data) %#ok<INUSD>
% References are currents: Ref = [iD_des, iE_des] (Amps)

Imax   = 300;
M_TANK = 16e6;

Ref = data.References;
if isempty(Ref)
    J = 0; return;
end
if size(Ref,2) ~= 2 && size(Ref,1) == 2
    Ref = Ref.'; % Np-by-2
end

Xk = X(2:end,:);
N  = min(size(Xk,1), size(Ref,1));
Xk  = Xk(1:N,:);
Ref = Ref(1:N,:);

iD = Xk(:,3);
iE = Xk(:,6);

iD_ref = Ref(:,1);
iE_ref = Ref(:,2);

% Mode flags (based on desired currents)
absMode = double(iD_ref > 1e-3);
delMode = double(iE_ref > 1e-3);

sI = max(Imax,1);

eD = (iD - iD_ref)/sI;
eE = (iE - iE_ref)/sI;

% Wrong-channel penalty: if absMode, punish iE; if delMode, punish iD
wrongAbs = (iE/sI);
wrongDel = (iD/sI);

% MV shaping
Um = U;
if size(Um,2) ~= 2 && size(Um,1) == 2
    Um = Um.';
end
Um = Um(1:min(size(Um,1),N),:);

uD = Um(:,1)/Imax;
uE = Um(:,2)/Imax;

% Tank regularization
m_tank = Xk(:,4);
mt = (m_tank - 0.5*M_TANK)/M_TANK;

% Weights (reuse your idea; now current-based)
wTrack = 800;
wWrong = 4000;
wU     = 0.5;
wRate  = 5;
wTank  = 2;

J_track = sum(eD.^2 + eE.^2);
J_wrong = sum(absMode.*(wrongAbs.^2) + delMode.*(wrongDel.^2));
J_u     = sum(uD.^2 + uE.^2);

if size(Um,1) >= 2
    dUm = diff(Um,1,1)/Imax;
    J_rate = sum(dUm(:).^2);
else
    J_rate = 0;
end

J_tank = sum(mt.^2);

J = wTrack*J_track + wWrong*J_wrong + wU*J_u + wRate*J_rate + wTank*J_tank;

if ~isfinite(J) || ~isreal(J)
    J = 1e12;
end
end
