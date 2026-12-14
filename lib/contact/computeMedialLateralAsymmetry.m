function out = computeMedialLateralAsymmetry(slaveBody, contactMask, femurFrame, isRightKnee)
%COMPUTEMEDIALLATERALASYMMETRY  Split a contact patch into medial vs lateral
% halves and report the asymmetry index, medial fraction, and per-side areas.
%
% INPUTS
%   slaveBody     struct from buildBodyStruct. Needs fields:
%                   .F           nFaces x 3      triangle vertex indices
%                   .V           nVerts x 3      vertex coordinates
%                   .triArea     nFaces x 1      triangle areas
%                   .triCentroid nFaces x 3      triangle centroids (world frame)
%   contactMask   nFaces x 1 logical. true = triangle is in contact (from
%                 computeContactArea_STS or your hybrid variant).
%   femurFrame    struct describing the femur Grood-Suntay frame at this
%                 frame, with fields:
%                   .origin   3x1   femur frame origin in world coords
%                   .i        3x1   anterior axis (unit)
%                   .j        3x1   superior/distal-proximal axis (unit)
%                   .k        3x1   medial-lateral axis (unit), oriented
%                                   so that +k points LATERAL for a right knee
%                 (Pull these from squeeze(gTfi(1:3,1,frame)) etc as you do
%                  already in Cylinder_contact_area.m.)
%   isRightKnee   logical. Used to flip the M-L axis convention so +k
%                 always means lateral.
%
% OUTPUT  out is a struct with fields:
%   A_total        total contact area (mm^2)
%   A_medial       medial contact area (mm^2)
%   A_lateral      lateral contact area (mm^2)
%   medialFrac     A_medial / A_total          (0..1)
%   AI             asymmetry index             (-1..+1)  positive = medial-biased
%   nContactTris   number of triangles in contact
%
% Convention
%   For a RIGHT knee, +k = lateral, so a triangle with positive projection
%   onto k is LATERAL; negative is MEDIAL. For a LEFT knee, sign is flipped.
%   The function applies this flip internally so the returned AI is always
%   "+ve means medial-biased" regardless of which knee you analyse.
%
% Example
%   for f = 1:nFrames
%       % ... compute contact mask for this frame ...
%       femurFrame.origin = squeeze(gTfi(1:3,4,f));
%       femurFrame.i      = squeeze(gTfi(1:3,1,f));
%       femurFrame.j      = squeeze(gTfi(1:3,2,f));
%       femurFrame.k      = squeeze(gTfi(1:3,3,f));
%       res(f) = computeMedialLateralAsymmetry(slaveBody, mask_f, femurFrame, true);
%   end
%   meanAI = mean([res.AI], 'omitnan');

    % ---- shape checks ----
    if islogical(contactMask) == false
        contactMask = logical(contactMask);
    end
    contactMask = contactMask(:);
    assert(numel(contactMask) == size(slaveBody.F,1), ...
        'contactMask length must equal number of slave triangles.');

    % ---- handle no-contact case ----
    if ~any(contactMask)
        out.A_total      = 0;
        out.A_medial     = 0;
        out.A_lateral    = 0;
        out.medialFrac   = NaN;
        out.AI           = NaN;
        out.nContactTris = 0;
        return
    end

    % ---- pull contact triangles ----
    centroids = slaveBody.triCentroid(contactMask, :);   % Nc x 3
    areas     = slaveBody.triArea(contactMask);          % Nc x 1

    % ---- vector from femur origin to each centroid ----
    rel = centroids - femurFrame.origin(:).';            % Nc x 3

    % ---- project onto medial-lateral axis ----
    kAxis = femurFrame.k(:);                             % 3 x 1
    proj  = rel * kAxis;                                 % Nc x 1
    %   proj > 0  -> +k side
    %   proj < 0  -> -k side

    % ---- map +k onto LATERAL (right knee), or MEDIAL (left knee, flipped) ----
    if isRightKnee
        isLateral = proj > 0;
    else
        isLateral = proj < 0;
    end
    isMedial = ~isLateral;

    % ---- areas per side ----
    A_lat = sum(areas(isLateral));
    A_med = sum(areas(isMedial));
    A_tot = A_lat + A_med;

    out.A_total      = A_tot;
    out.A_medial     = A_med;
    out.A_lateral    = A_lat;
    out.medialFrac   = A_med / A_tot;
    out.AI           = (A_med - A_lat) / A_tot;
    out.nContactTris = nnz(contactMask);
end