function mc_selfcheck()
% Standalone check of the GS-perturbation algebra used in the MC edits.
% No STLs, data, or toolboxes needed. Paste the printed output back.

rng(1);

% --- sigmas exactly as in Edit 1: [medshift ant sup flex medrot lattilt] ---
sigmas = [0.34 1.43 0.40 0.00 0.56 2.22];   % mm,mm,mm,deg,deg,deg
fprintf('sigma vector: [%.2f %.2f %.2f %.2f %.2f %.2f]\n', sigmas);
fprintf('flexion sigma (slot 4) = %.3f  (MUST be 0)\n\n', sigmas(4));

% --- a nominal relative pose femT_pat (arbitrary but realistic) ---
ang = deg2rad([12 -5 8]);          % some flexion/medrot/lattilt baked in
Rn  = eul2rotmZYX(ang);
femT_pat = eye(4); femT_pat(1:3,1:3) = Rn; femT_pat(1:3,4) = [3;-2;30];

% =====================================================================
% CHECK A: with flexion sigma = 0, the flexion component of the
%          perturbed relative pose must not change across trials.
% =====================================================================
nT = 2000;
flexNom = gsFlexion(femT_pat);
dFlex = nan(nT,1); dMedrot = nan(nT,1); dLattilt = nan(nT,1);
dTx = nan(nT,1); dTy = nan(nT,1); dTz = nan(nT,1);
for t = 1:nT
    nv = sigmas.*randn(1,6);
    dT_GS = noiseTransformFromVec(nv);
    P = dT_GS * femT_pat;                 % <-- the edit
    [fx,my,lt] = gsAngles(P);
    dFlex(t)    = fx - flexNom;
    dMedrot(t)  = my - gsMedrot(femT_pat);
    dLattilt(t) = lt - gsLattilt(femT_pat);
    d = P(1:3,4) - femT_pat(1:3,4);
    dTx(t)=d(1); dTy(t)=d(2); dTz(t)=d(3);
end
fprintf('--- CHECK A: spread of each GS DOF after perturbation ---\n');
fprintf('  flexion   std = %7.4f deg   (EXPECT ~0)\n', std(dFlex));
fprintf('  medrot    std = %7.4f deg   (EXPECT ~%.2f)\n', std(dMedrot), sigmas(5));
fprintf('  lat tilt  std = %7.4f deg   (EXPECT ~%.2f)\n', std(dLattilt), sigmas(6));
fprintf('  trans x   std = %7.4f mm    (EXPECT ~%.2f)\n', std(dTx), sigmas(1));
fprintf('  trans y   std = %7.4f mm    (EXPECT ~%.2f)\n', std(dTy), sigmas(2));
fprintf('  trans z   std = %7.4f mm    (EXPECT ~%.2f)\n\n', std(dTz), sigmas(3));

% =====================================================================
% CHECK B: inv(femT_pat) gives a consistent inverse (both directions
%          describe the SAME relative pose).
% =====================================================================
nv = sigmas.*randn(1,6);
P  = noiseTransformFromVec(nv) * femT_pat;
err = norm(P*inv(P) - eye(4), 'fro');
fprintf('--- CHECK B: inverse consistency ---\n');
fprintf('  ||P*inv(P) - I|| = %.3e   (EXPECT ~0)\n\n', err);

% =====================================================================
% CHECK C: rotation stays orthonormal (no skew creeping in).
% =====================================================================
R = P(1:3,1:3);
fprintf('--- CHECK C: orthonormality of perturbed rotation ---\n');
fprintf('  ||R''*R - I|| = %.3e   det(R) = %.4f   (EXPECT ~0 and 1)\n\n', ...
        norm(R'*R - eye(3),'fro'), det(R));

% =====================================================================
% CHECK D: zero-noise trial must reproduce the nominal pose exactly.
% =====================================================================
P0 = noiseTransformFromVec(zeros(1,6)) * femT_pat;
fprintf('--- CHECK D: zero-noise identity ---\n');
fprintf('  ||P0 - femT_pat|| = %.3e   (EXPECT 0)\n', norm(P0-femT_pat,'fro'));
end

% ---------- inlined copy of YOUR noiseTransformFromVec ----------
function dT = noiseTransformFromVec(nv)
    tx=nv(1); ty=nv(2); tz=nv(3);
    rx=deg2rad(nv(4)); ry=deg2rad(nv(5)); rz=deg2rad(nv(6));
    Rx=[1 0 0;0 cos(rx) -sin(rx);0 sin(rx) cos(rx)];
    Ry=[cos(ry) 0 sin(ry);0 1 0;-sin(ry) 0 cos(ry)];
    Rz=[cos(rz) -sin(rz) 0;sin(rz) cos(rz) 0;0 0 1];
    dT=eye(4); dT(1:3,1:3)=Rz*Ry*Rx; dT(1:3,4)=[tx;ty;tz];
end

% ---------- small helpers (ZYX Euler readout, matching x=ML,y=AP,z=sup) ----------
function R = eul2rotmZYX(a)   % a = [rx ry rz] rad
    rx=a(1); ry=a(2); rz=a(3);
    Rx=[1 0 0;0 cos(rx) -sin(rx);0 sin(rx) cos(rx)];
    Ry=[cos(ry) 0 sin(ry);0 1 0;-sin(ry) 0 cos(ry)];
    Rz=[cos(rz) -sin(rz) 0;sin(rz) cos(rz) 0;0 0 1];
    R=Rz*Ry*Rx;
end
function fx = gsFlexion(T),  [fx,~,~]=gsAngles(T); end
function my = gsMedrot(T),   [~,my,~]=gsAngles(T); end
function lt = gsLattilt(T),  [~,~,lt]=gsAngles(T); end
function [flex,medrot,lattilt] = gsAngles(T)
    % decompose rotation back to the rx(ML)/ry(AP)/rz(sup) used above
    R=T(1:3,1:3);
    ry = asin(max(-1,min(1,R(1,3))));
    rx = atan2(-R(2,3), R(3,3));
    rz = atan2(-R(1,2), R(1,1));
    flex=rad2deg(rx); medrot=rad2deg(ry); lattilt=rad2deg(rz);
end