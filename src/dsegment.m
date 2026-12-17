function d = dsegment(p, pv)
%DSEGMENT  Vectorized point-to-polyline distance (DistMesh Mod V1.0).
%   D = DSEGMENT(P, PV) has the same interface as the upstream v1.2 routine.
%   Copyright (C) 2004-2026 Per-Olof Persson. MIT Licensed.
%
%   Unlike the scalar double loop in the original, all points are processed
%   together for each segment through implicit expansion. The output is an
%   np-by-(nvs-1) matrix, exactly as in the original implementation.

    ns = size(pv, 1) - 1;
    np = size(p, 1);
    if ns <= 0 || np <= 0
        d = zeros(np, max(ns, 0));
        return;
    end

    ax = pv(1:ns, 1).';
    ay = pv(1:ns, 2).';
    vx = (pv(2:end, 1) - pv(1:ns, 1)).';
    vy = (pv(2:end, 2) - pv(1:ns, 2)).';
    c2 = vx.^2 + vy.^2;
    invc2 = zeros(1, ns);
    ok = c2 > 0;
    invc2(ok) = 1 ./ c2(ok);

    dx = p(:, 1) - ax;
    dy = p(:, 2) - ay;
    t = (dx .* vx + dy .* vy) .* invc2;
    t = min(max(t, 0), 1);
    qx = dx - t .* vx;
    qy = dy - t .* vy;
    d = sqrt(qx.^2 + qy.^2);
end
