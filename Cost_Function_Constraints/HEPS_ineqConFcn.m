function cineq = HEPS_ineqConFcn(X, U, e, data) %#ok<INUSD>
% References are currents: Ref=[iD_des, iE_des]
% Inequality constraints c<=0:
% 1) 0 <= m_tank <= 8e6
% 2) absMode -> iE_ref <= epsI
%    delMode -> iD_ref <= epsI
% 3) product cap iD*iE <= IprodMax

epsI    = 0.5;      % [A]
M_TANK  = 16e6;
IprodMax = 15;      % [A^2]

Um = U;
if size(Um,2) ~= 2 && size(Um,1) == 2
    Um = Um.';
end

Xk = X(2:end,:);
N  = min(size(Xk,1), size(Um,1));
Xk = Xk(1:N,:);
Um = Um(1:N,:);

% Tank bounds
m_tank = Xk(:,4);
c_tank_low  = -m_tank;
c_tank_high = m_tank - M_TANK;

% References (N-by-2)
Ref = data.References;
if size(Ref,2) ~= 2 && size(Ref,1) == 2
    Ref = Ref.';
end
Ref = Ref(1:N,:);

iD_ref = Ref(:,1);
iE_ref = Ref(:,2);

absMode = double(iD_ref > 1e-3);
delMode = double(iE_ref > 1e-3);

% Mode enforcement on MVs
c_iE = absMode .* (Um(:,2) - epsI);  % absMode -> iE <= epsI
c_iD = delMode .* (Um(:,1) - epsI);  % delMode -> iD <= epsI

% Prevent simultaneous high currents
c_prod = (Um(:,1).*Um(:,2)) - IprodMax;

cineq = [c_tank_low; c_tank_high; c_iE; c_iD; c_prod];

bad = ~isfinite(cineq) | ~isreal(cineq);
if any(bad), cineq(bad)=1e6; end
end
