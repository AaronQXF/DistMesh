function tests = testDistMeshMod
%TESTDISTMESHMOD  Portable regression tests for DistMesh Mod V1.0.
%   Run from the repository root with: results = runtests('tests');
%   These tests use only the public checkout and base MATLAB functionality.

    tests = functiontests(localfunctions);
end

function setupOnce(~)
    testDir = fileparts(mfilename('fullpath'));
    rootDir = fileparts(testDir);
    addpath(fullfile(rootDir, 'src'), '-begin');
    rehash;
end

function testDsegmentMatchesReference(testCase)
    pv = [0 0; 2 0; 2 2; 2 2];
    p = [1 0; 1 1; 3 0; 2 3; -1 0];
    expected = [0 1 sqrt(5); ...
                1 1 sqrt(2); ...
                1 1 sqrt(5); ...
                3 1 1; ...
                1 3 sqrt(13)];

    d = dsegment(p, pv);
    testCase.verifySize(d, [5 3]);
    testCase.verifyEqual(d, expected, 'AbsTol', 1e-13);

    % Empty point sets, an open single point, and an empty edge set.
    testCase.verifySize(dsegment(zeros(0, 2), pv), [0 3]);
    testCase.verifySize(dsegment(p, [0 0]), [5 0]);
    testCase.verifySize(dsegment(zeros(0, 2), [(0:5)', zeros(6, 1)]), [0 5]);
end

function testConvexPolygonDistanceAndGradient(testCase)
    pv = [0 0; 1 0; 1 1; 0 1; 0 0];
    p = [0.5 0.5; 0.2 0.8; 1.5 0.5; -0.5 0.2; ...
         0.2 1.2; 0.2 -0.5; -1 -1; 1.2 -0.2];
    expected = [-0.5; -0.2; 0.5; 0.5; ...
                0.2; 0.5; sqrt(2); hypot(0.2, 0.2)];

    testCase.verifyEqual(dpoly(p, pv), expected, 'AbsTol', 1e-13);
    testCase.verifyEqual(dpoly(p, flipud(pv)), expected, 'AbsTol', 1e-13);

    [d, gx, gy, analytic, smoothGrad] = dmPolyDist(p, pv, true);
    testCase.verifyTrue(analytic);
    testCase.verifyEqual(d, expected, 'AbsTol', 1e-13);
    testCase.verifyEqual(smoothGrad, [true(6, 1); false(2, 1)]);
    testCase.verifyEqual(hypot(gx, gy), ones(size(p, 1), 1), 'AbsTol', 1e-12);

    % Exterior points with smooth edge-interior projections have unambiguous directions.
    testCase.verifyEqual(gx(3:6), [1; -1; 0; 0], 'AbsTol', 1e-12);
    testCase.verifyEqual(gy(3:6), [0; 0; 1; -1], 'AbsTol', 1e-12);

    [dCW, gxCW, gyCW, analyticCW] = dmPolyDist(p, flipud(pv), true);
    testCase.verifyTrue(analyticCW);
    testCase.verifyEqual(dCW, expected, 'AbsTol', 1e-13);
    testCase.verifyEqual(gxCW(3:6), gx(3:6), 'AbsTol', 1e-12);
    testCase.verifyEqual(gyCW(3:6), gy(3:6), 'AbsTol', 1e-12);
end

function testNonConvexPolygonFallback(testCase)
    pv = [0 0; 1 0; 1 0.4; 0.4 0.4; 0.4 1; 0 1; 0 0];
    p = [0.2 0.2; 0.8 0.8; 0.4 0.4; 0.2 1.2; -0.1 0.2];
    expected = [-0.2; 0.4; 0; 0.2; 0.1];  % Nearest foot of (0.8,0.8) is (0.8,0.4)

    testCase.verifyEqual(dpoly(p, pv), expected, 'AbsTol', 1e-13);
    [d, gx, gy, analytic, smoothGrad] = dmPolyDist(p, pv, true);
    testCase.verifyFalse(analytic);
    testCase.verifyEqual(d, expected, 'AbsTol', 1e-13);
    testCase.verifyEmpty(gx);
    testCase.verifyEmpty(gy);
    testCase.verifyFalse(any(smoothGrad));
end

function testHeadlessTwoOutputsAndOptionalStats(testCase)
    saveRandomState(testCase);
    rand('state', 7);
    fd = @(p) sqrt(sum(p.^2, 2)) - 1;
    h0 = 0.25;
    bbox = [-1 -1; 1 1];
    figuresBefore = findall(0, 'Type', 'figure');

    [p, t] = distmesh2d(fd, @huniform, h0, bbox, []);
    validateTriangleMesh(testCase, p, t);
    testCase.verifyEqual(numel(findall(0, 'Type', 'figure')), numel(figuresBefore), ...
        'The two-output call must not create a figure.');

    rand('state', 7);
    [p2, t2, stats] = distmesh2d(fd, @huniform, h0, bbox, []);
    validateTriangleMesh(testCase, p2, t2);
    testCase.verifyEqual(p2, p, 'AbsTol', 0);
    testCase.verifyEqual(t2, t, 'AbsTol', 0);
    testCase.verifyEqual(numel(findall(0, 'Type', 'figure')), numel(figuresBefore), ...
        'Requesting stats must not create a figure.');

    expectedFields = {'iterations'; 'retriangulations'; 'densityRemovals'; ...
                      'finalNodes'; 'finalTriangles'};
    testCase.verifyEqual(sort(fieldnames(stats)), sort(expectedFields));
    testCase.verifyGreaterThan(stats.iterations, 0);
    testCase.verifyGreaterThan(stats.retriangulations, 0);
    testCase.verifyGreaterThanOrEqual(stats.densityRemovals, 0);
    testCase.verifyEqual(stats.finalNodes, size(p, 1));
    testCase.verifyEqual(stats.finalTriangles, size(t, 1));
end

function testConvexPolygonMeshWithDirectDpoly(testCase)
    saveRandomState(testCase);
    rand('state', 11);
    theta = (0:5)' * pi / 3;
    vertices = [cos(theta), sin(theta)];
    pv = [vertices; vertices(1, :)];       % Closed vertex list
    expectedArea = 3 * sqrt(3) / 2;        % Regular hexagon inscribed in unit circle

    [p, t, stats] = distmesh2d(@dpoly, @huniform, 0.25, [-1 -1; 1 1], pv, pv);
    validateTriangleMesh(testCase, p, t);
    area = sum(signedTriangleAreas(p, t));
    testCase.verifyEqual(area, expectedArea, 'AbsTol', 1e-9);
    testCase.verifyGreaterThan(min(simpqual(p, t)), 0.25);
    testCase.verifyEqual(stats.finalNodes, size(p, 1));
    testCase.verifyEqual(stats.finalTriangles, size(t, 1));

    % Boundary fixed points supplied directly to the optimized polygon path survive.
    for k = 1:size(vertices, 1)
        distanceToVertex = hypot(p(:, 1) - vertices(k, 1), p(:, 2) - vertices(k, 2));
        testCase.verifyLessThanOrEqual(min(distanceToVertex), 1e-12);
    end
end

function testOfficialTwoDimensionalExamples(testCase)
    saveRandomState(testCase);
    names = {'unit circle', 'rectangle with hole', 'polygon', ...
             'ellipse', 'graded square', 'airfoil'};
    for k = 1:numel(names)
        rand('state', 42);
        [p, t] = exampleMesh(k);
        validateTriangleMesh(testCase, p, t);
        testCase.verifyGreaterThan(size(p, 1), 40, names{k});
        testCase.verifyGreaterThan(min(simpqual(p, t)), 0.2, names{k});
        area = sum(signedTriangleAreas(p, t));
        testCase.verifyGreaterThan(area, 0, names{k});
    end
end

function [p, t] = exampleMesh(id)
    switch id
        case 1
            fd = @(p) sqrt(sum(p.^2, 2)) - 1;
            [p, t] = distmesh2d(fd, @huniform, 0.2, [-1 -1; 1 1], []);
        case 2
            fd = @(p) ddiff(drectangle(p, -1, 1, -1, 1), dcircle(p, 0, 0, 0.5));
            fh = @(p) 0.05 + 0.3 * dcircle(p, 0, 0, 0.5);
            pfix = [-1 -1; -1 1; 1 -1; 1 1];
            [p, t] = distmesh2d(fd, fh, 0.05, [-1 -1; 1 1], pfix);
        case 3
            pv = [-0.4 -0.5; 0.4 -0.2; 0.4 -0.7; 1.5 -0.4; 0.9 0.1; ...
                   1.6 0.8; 0.5 0.5; 0.2 1.0; 0.1 0.4; -0.7 0.7; -0.4 -0.5];
            [p, t] = distmesh2d(@dpoly, @huniform, 0.1, [-1 -1; 2 1], pv, pv);
        case 4
            fd = @(p) p(:, 1).^2 / 2^2 + p(:, 2).^2 / 1^2 - 1;
            [p, t] = distmesh2d(fd, @huniform, 0.2, [-2 -1; 2 1], []);
        case 5
            fd = @(p) drectangle(p, 0, 1, 0, 1);
            fh = @(p) min(min(0.01 + 0.3 * abs(dcircle(p, 0, 0, 0)), ...
                0.025 + 0.3 * abs(dpoly(p, [0.3 0.7; 0.7 0.5]))), 0.15);
            pfix = [0 0; 1 0; 0 1; 1 1];
            [p, t] = distmesh2d(fd, fh, 0.01, [0 0; 1 1], pfix);
        case 6
            hlead = 0.01; htrail = 0.04; hmax = 2; circx = 2; circr = 4;
            a = 0.12 / 0.2 * [0.2969, -0.1260, -0.3516, 0.2843, -0.1036];
            fd = @(p) ddiff(dcircle(p, circx, 0, circr), ...
                (abs(p(:, 2)) - polyval([a(5:-1:2), 0], p(:, 1))).^2 - a(1)^2 * p(:, 1));
            fh = @(p) min(min(hlead + 0.3 * dcircle(p, 0, 0, 0), ...
                htrail + 0.3 * dcircle(p, 1, 0, 0)), hmax);
            fixx = 1 - htrail * cumsum(1.3.^(0:4)');
            fixy = a(1) * sqrt(fixx) + polyval([a(5:-1:2), 0], fixx);
            fix = [[circx + [-1, 1, 0, 0] * circr; 0, 0, circr * [-1, 1]]'; ...
                    0, 0; 1, 0; fixx, fixy; fixx, -fixy];
            box = [circx - circr, -circr; circx + circr, circr];
            h0 = min([hlead, htrail, hmax]);
            [p, t] = distmesh2d(fd, fh, h0, box, fix);
        otherwise
            error('testDistMeshMod:unknownExample', 'Unknown example id.');
    end
end

function saveRandomState(testCase)
    originalState = rand('state');
    testCase.addTeardown(@() rand('state', originalState));
end

function validateTriangleMesh(testCase, p, t)
    testCase.verifyTrue(isnumeric(p) && size(p, 2) == 2);
    testCase.verifyTrue(isnumeric(t) && size(t, 2) == 3);
    testCase.verifyGreaterThan(size(p, 1), 2);
    testCase.verifyGreaterThan(size(t, 1), 0);
    testCase.verifyTrue(all(isfinite(p(:))));
    testCase.verifyTrue(all(t(:) == round(t(:))));
    testCase.verifyTrue(all(t(:) >= 1 & t(:) <= size(p, 1)));
    testCase.verifyEqual(numel(unique(t(:))), size(p, 1), ...
        'fixmesh should leave no unused vertices.');
    testCase.verifyGreaterThan(min(signedTriangleAreas(p, t)), 0, ...
        'All triangles should have positive signed area after orientation fixing.');
end

function area = signedTriangleAreas(p, t)
    v1 = p(t(:, 2), :) - p(t(:, 1), :);
    v2 = p(t(:, 3), :) - p(t(:, 1), :);
    area = 0.5 * (v1(:, 1) .* v2(:, 2) - v1(:, 2) .* v2(:, 1));
end
