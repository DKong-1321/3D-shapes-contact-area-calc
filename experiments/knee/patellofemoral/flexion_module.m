% flexion_module.m
% -------------------------------------------------------------------------
% Drop-in flexion resolver for the PF-contact pipeline.
%
% PROBLEM IT SOLVES
%   * MMO-11 : tibia landmarks lost  -> flexion can ONLY come from Native (verified
%              perfect, r=+/-1 vs motion).
%   * MMO-10 : has tibia landmarks AND a verified-perfect Native -> used as the
%              CALIBRATION anchor (compute flexion both ways, learn sign+offset).
%   * MMO-09 : Native is the WRONG trial (r~0.13) -> flexion is recomputed from the
%              motion file itself (Femur vs Tibia), then mapped onto the Native
%              convention using the transform learned from MMO-10.
%
% Both MMO-09 and MMO-10 are LEFT knees, so the sign/zero transform learned on
% MMO-10 transfers to MMO-09.
%
% HOW FLEXION IS COMPUTED FROM MOTION
%   1. Build an anatomical TIBIA frame from 3 digitised points:
%        ML axis  = medial -> lateral            (e1)
%        long axis= distal  -> knee (proximal)   (e2, made perpendicular to e1)
%        AP axis  = e1 x e2                       (e3)
%   2. Per frame, express the femur relative to the tibia:
%        tibT_fem = (Tib_track * trackerT_anat_tib) \ (Fem_track * trackerT_anat_fem)
%   3. Flexion = rotation of that relative pose about the tibial ML axis,
%        flex = atan2(R(3,2), R(3,3))  [deg]
%      (sign/zero are arbitrary here; calibration fixes them.)
%
% CALIBRATION (done on MMO-10)
%   Compare motion-derived flexion fM against the trusted Native flexion fN over
%   the frames they share. Fit  fN ~ a*fM + b  with a constrained to +/-1
%   (a flip or not) and b the offset. Store [a,b]; apply to MMO-09.
%
% PUBLIC ENTRY POINT
%   flex = resolveFlexion(spec, kinDir, nativeFile, M, frameIdx, cal, opts)
%     returns flexion (deg) at the requested motion frames, on the common
%     (Native) convention, using whichever source is right for that specimen.
%   cal = calibrateFromMMO10(...) builds the [a,b] transform once, up front.
% -------------------------------------------------------------------------

%% =========================================================================
%% Build an anatomical tibia frame (mirrors defineBodyFixedFrameFemur_v2 style)
%% =========================================================================
function trackerT_anat_tib = defineBodyFixedFrameTibia(tL_med, tL_lat, tL_dist, right_knee)
% tL_* are 1x3 landmark positions IN THE TIBIA TRACKER FRAME (same space the
% femur/patella landmark functions use). Returns the 4x4 transform that maps
% anatomical-tibia coords -> tibia-tracker coords (so it is used the same way
% as trackerT_anat_fem: wT_anatTib = Tib_track * trackerT_anat_tib).
    tL_med  = tL_med(:)';  tL_lat = tL_lat(:)';  tL_dist = tL_dist(:)';

    % ML axis: medial -> lateral. For a LEFT knee, lateral is to the +X-ish
    % side; the exact direction is irrelevant because calibration fixes the
    % flexion sign. We keep a consistent rule for both knees here.
    e1 = tL_lat - tL_med;                 % medial -> lateral
    e1 = e1 / norm(e1);

    % provisional long axis: distal -> midpoint of med/lat (i.e. up the shank)
    midML = 0.5*(tL_med + tL_lat);
    up    = midML - tL_dist;              % distal -> proximal
    up    = up / norm(up);

    % make long axis exactly perpendicular to ML
    e2 = up - (up*e1')*e1;
    e2 = e2 / norm(e2);

    % AP axis completes a right-handed frame
    e3 = cross(e1, e2);
    e3 = e3 / norm(e3);

    % re-orthogonalise ML against the other two (numerical hygiene)
    e1 = cross(e2, e3); e1 = e1/norm(e1);

    if right_knee
        % flip ML and AP so handedness/labelling is mirror-consistent
        e1 = -e1; e3 = -e3;
    end

    R = [e1(:), e2(:), e3(:)];            % columns = anat axes in tracker frame
    origin = midML(:);                    % knee-centre as anatomical origin

    trackerT_anat_tib = eye(4);
    trackerT_anat_tib(1:3,1:3) = R;
    trackerT_anat_tib(1:3,4)   = origin;
end

%% =========================================================================
%% Motion-derived tibiofemoral flexion at given frames (RAW, uncalibrated)
%% =========================================================================
function flexRaw = flexionFromMotionTF(M, trackerT_anat_fem, trackerT_anat_tib, frameIdx)
    frameIdx = frameIdx(:);
    n = numel(frameIdx);
    flexRaw = nan(n,1);
    for k = 1:n
        f = frameIdx(k);
        Tf = M.Femur.T(:,:,f);
        Tt = M.Tibia.T(:,:,f);
        if any(~isfinite(Tf(:))) || any(~isfinite(Tt(:))), continue; end
        wFem = Tf * trackerT_anat_fem;
        wTib = Tt * trackerT_anat_tib;
        tibT_fem = wTib \ wFem;            % femur expressed in tibia anat frame
        R = tibT_fem(1:3,1:3);
        % flexion = rotation about tibial ML axis (X). atan2 keeps full range.
        flexRaw(k) = atan2d(R(3,2), R(3,3));
    end
end

%% =========================================================================
%% Calibrate motion flexion -> Native convention using MMO-10
%% =========================================================================
function cal = calibrateFromMMO10(M, trackerT_anat_fem, trackerT_anat_tib, ...
                                  nativeFile, FLEX_COL)
% Learns [a,b] so that  fNative ~ a*fMotion + b, with a in {+1,-1}.
% MMO-10 has equal-length Native and motion (row==frame), so we can compare
% directly frame by frame.
    nFrames = size(M.Femur.T,3);
    frameIdx = (1:nFrames)';

    fM = flexionFromMotionTF(M, trackerT_anat_fem, trackerT_anat_tib, frameIdx);
    fN = readNativeFlexion(nativeFile, FLEX_COL);     % length = Native rows

    nC = min(numel(fM), numel(fN));
    fM = fM(1:nC); fN = fN(1:nC);
    ok = isfinite(fM) & isfinite(fN);
    fM = fM(ok); fN = fN(ok);
    assert(numel(fM) > 10, 'Calibration: too few overlapping finite frames.');

    % try a = +1 and a = -1, pick whichever gives the better fit; b = mean(fN - a*fM)
    best = struct('a',1,'b',0,'rmse',inf,'r',0);
    for a = [1 -1]
        b = mean(fN - a*fM);
        pred = a*fM + b;
        rmse = sqrt(mean((fN - pred).^2));
        r    = corrSafeLocal(fN, pred);
        if rmse < best.rmse
            best = struct('a',a,'b',b,'rmse',rmse,'r',r);
        end
    end
    cal = best;
    fprintf(['[calib MMO-10] a=%+d  b=%+.2f deg  RMSE=%.2f deg  r=%.3f\n' ...
             '              (motion-derived flexion mapped onto the Native convention)\n'], ...
             cal.a, cal.b, cal.rmse, cal.r);
    if cal.rmse > 5 || abs(cal.r) < 0.95
        warning(['MMO-10 calibration fit is loose (RMSE=%.2f, r=%.3f). The tibial ' ...
                 'frame definition may not match the Native one; inspect before trusting MMO-09.'], ...
                 cal.rmse, cal.r);
    end
end

%% =========================================================================
%% Per-specimen flexion resolver: picks the right source automatically
%% =========================================================================
function flex = resolveFlexion(srcMode, M, trackerT_anat_fem, trackerT_anat_tib, ...
                               nativeFile, FLEX_COL, frameIdx, cal, zeroAtStart)
% srcMode : 'native'          -> read Native, direct row==frame (MMO-11, MMO-10)
%           'motion_calib'    -> compute from motion, apply MMO-10 cal (MMO-09)
% zeroAtStart : subtract the most-extended value so flexion starts at 0.
    frameIdx = frameIdx(:);
    switch lower(srcMode)
        case 'native'
            fN = readNativeFlexion(nativeFile, FLEX_COL);
            fi = min(max(round(frameIdx),1), numel(fN));
            flex = fN(fi);

        case 'motion_calib'
            assert(isfield(M,'Tibia'), 'motion_calib needs a Tibia body in the motion file.');
            assert(~isempty(trackerT_anat_tib), 'motion_calib needs a tibial anatomical frame.');
            fRaw = flexionFromMotionTF(M, trackerT_anat_fem, trackerT_anat_tib, frameIdx);
            flex = cal.a * fRaw + cal.b;     % map onto Native convention

        otherwise
            error('Unknown srcMode: %s', srcMode);
    end

    if zeroAtStart
        ref = min(flex, [], 'omitnan');      % most-extended pose -> 0 deg
        if ~isempty(ref) && isfinite(ref), flex = flex - ref; end
    end
end

%% =========================================================================
%% Helpers
%% =========================================================================
function fN = readNativeFlexion(nativeFile, FLEX_COL)
    S = load(nativeFile); fn = fieldnames(S); raw = S.(fn{1});
    if iscell(raw), Mmat = raw{1};
    elseif isstruct(raw), sf = fieldnames(raw); Mmat = raw.(sf{1});
    else, Mmat = raw; end
    Mmat = double(Mmat);
    assert(size(Mmat,2) >= FLEX_COL, 'Native has %d cols; FLEX_COL=%d invalid.', size(Mmat,2), FLEX_COL);
    fN = Mmat(:, FLEX_COL);
end

function r = corrSafeLocal(a,b)
    if numel(a) < 3, r = NaN; return; end
    c = corrcoef(a,b); r = c(1,2);
end