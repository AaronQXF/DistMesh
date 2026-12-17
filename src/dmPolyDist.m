function [d, gx, gy, analytic, smoothGrad] = dmPolyDist(p, pv, needGrad)
%DMPOLYDIST  Cached signed distance and analytic gradient to a polygon.
%   New internal helper introduced by DistMesh Mod V1.0. In normal use it is
%   called by distmesh2d and dpoly rather than directly by application code.
%   This added implementation is distributed under the MIT License alongside
%   upstream DistMesh (Copyright (C) 2004-2026 Per-Olof Persson); it is not
%   an original upstream routine.
%   [D,GX,GY,ANALYTIC] = DMPOLYDIST(P,PV,NEEDGRAD) is the optimized engine
%   behind dpoly. Polygon metadata is built once and reused while the same
%   PV is passed repeatedly during DistMesh iterations. Convex closed
%   polygons use vectorized half-plane tests and point-to-segment distance.
%   General polygons retain the upstream dpoly/inpolygon semantics.

    if nargin < 3
        needGrad = false;
    end
    np = size(p, 1);
    d = zeros(np, 1);
    gx = d;
    gy = d;
    analytic = false;
    smoothGrad = false(np, 1);
    if np == 0
        return;
    end

    persistent cachedPV cache
    if isempty(cachedPV) || ~isequal(size(pv), size(cachedPV)) || ~isequal(pv, cachedPV)
        cachedPV = pv;
        cache = buildCache(pv);
    end
    c = cache;
    analytic = c.convex;

    if c.convex
        dx = p(:, 1) - c.ax;
        dy = p(:, 2) - c.ay;
        t = (dx .* c.vx + dy .* c.vy) .* c.invc2;
        t = min(max(t, 0), 1);
        qx = dx - t .* c.vx;
        qy = dy - t .* c.vy;
        [dist, nearest] = min(sqrt(qx.^2 + qy.^2), [], 2);
        inside = all((dy .* c.vx - dx .* c.vy) * c.side >= 0, 2);
        d = dist;
        d(inside) = -dist(inside);
        if needGrad
            nd = numel(dist);
            % qx/qy are np-by-ns; nearest is each row's minimizing column.
            lin = (1:nd).' + (nearest - 1) * np;
            ok = dist > 0;
            gx(ok) = qx(lin(ok)) ./ dist(ok);
            gy(ok) = qy(lin(ok)) ./ dist(ok);
            gx(inside) = -gx(inside);
            gy(inside) = -gy(inside);
            % At clamped segment endpoints the exact nearest-point field is
            % not smooth. Flag only edge-interior projections so callers can
            % keep the upstream finite-difference gradient at polygon corners.
            tnear = t(lin);
            smoothGrad = tnear > 1e-12 & tnear < 1 - 1e-12;
        end
        return;
    end

    d = min(dsegment(p, pv), [], 2);
    inside = inpolygon(p(:, 1), p(:, 2), pv(:, 1), pv(:, 2));
    d(inside) = -d(inside);
    if needGrad
        gx = [];
        gy = [];
    end
end

function c = buildCache(pv)
%BUILDCACHE  Validate convexity once and precompute row vectors for edges.
    c = struct('convex', false);
    ns = size(pv, 1) - 1;
    if ns < 3 || size(pv, 2) ~= 2 || ~isequal(pv(1, :), pv(end, :))
        return;
    end
    e = diff(pv, 1, 1);
    turn = e(:, 1) .* e([2:ns, 1], 2) - e(:, 2) .* e([2:ns, 1], 1);
    scale = max(abs(turn));
    if ~isfinite(scale) || scale == 0
        return;
    end
    tol = 64 * eps(scale);
    if all(turn >= -tol)
        side = 1;
    elseif all(turn <= tol)
        side = -1;
    else
        return;
    end
    c.ax = pv(1:ns, 1).';
    c.ay = pv(1:ns, 2).';
    c.vx = (pv(2:end, 1) - pv(1:ns, 1)).';
    c.vy = (pv(2:end, 2) - pv(1:ns, 2)).';
    c2 = c.vx.^2 + c.vy.^2;
    c.invc2 = zeros(1, ns);
    ok = c2 > 0;
    c.invc2(ok) = 1 ./ c2(ok);
    c.side = side;
    c.ns = ns;
    c.convex = true;
end
