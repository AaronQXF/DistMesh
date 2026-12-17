function d = dpoly(p, pv)
%DPOLY  Signed distance to a polygon (DistMesh Mod V1.0).
%   Copyright (C) 2004-2026 Per-Olof Persson. MIT Licensed.
%
%   D = DPOLY(P,PV) has the same interface as the upstream v1.2 routine.
%   Drop-in replacement with the upstream geometry convention. The actual
%   cached vectorized implementation is dmPolyDist; distmesh2d also calls
%   that engine directly for analytic boundary projection on convex cells.
    d = dmPolyDist(p, pv, false);
end
