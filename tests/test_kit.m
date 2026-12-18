function test_kit()
% Tests of the GWO-style CNO package (MATLAB). Run in MATLAB from this folder:  test_kit
% Writes f23_values_matlab.csv and eng_values_matlab.csv (for the Python test), and kit_results.txt and three pictures
% into tests/out.
here = fileparts(mfilename('fullpath')); root = fileparts(here);
kit = fullfile(root, 'CNO for 23 functions'); own = fullfile(root, 'CNO for your problem');
eng = fullfile(root, 'CNO for engineering problems');
out = fullfile(here, 'out'); if ~exist(out, 'dir'), mkdir(out); end
addpath(here); addpath(kit);
nPass = 0; nFail = 0;
fid = fopen(fullfile(out, 'kit_results.txt'), 'w');
say(sprintf('MATLAB %s', version));

% 1. The algorithm lines of the kit CNO.m are those of the published CNO.m (v1.0.2, here tests/CNO_v1.m), except
%    the line of the first population
newText = fileread(fullfile(kit, 'CNO.m')); oldText = fileread(fullfile(here, 'CNO_v1.m'));
iNew = strfind(newText, sprintf('\nH = 5;')); iOld = strfind(oldText, sprintf('\nH = 5;'));
oldLine = 'N0 = max(N_MIN, N0_PER_D * D); N = N0;';
newLines = sprintf(['if nargin < 5, N0 = N0_PER_D * D; end       %% first population: SearchAgents_no in the ', ...
                    'GWO-style call\nN0 = max(N_MIN, round(N0)); N = N0;']);
oldBody = oldText(iOld:end);
check(numel(iNew) == 1 && numel(iOld) == 1 && numel(strfind(oldBody, oldLine)) == 1 && ...
      strcmp(newText(iNew:end), strrep(oldBody, oldLine, newLines)), ...
      'algorithm lines identical to v1.0.2 except the line of the first population');
check(strcmp(newText, fileread(fullfile(own, 'CNO.m'))) && strcmp(newText, fileread(fullfile(eng, 'CNO.m'))) && ...
      strcmp(newText, fileread(fullfile(root, 'CNO.m'))), 'CNO.m of the three folders and of the top level identical');

% 2. SearchAgents_no = 10*dim and the same random numbers -> bit-identical to v1.0.2 (13 functions, 3 seeds, 2 budgets)
fun = {'F1','F5','F7','F8','F9','F10','F12','F14','F15','F17','F19','F21','F23'};
same = true;
for j = 1:numel(fun)
    [lb, ub, dim, fobj] = Get_Functions_details(fun{j});
    for seed = 1:3
        for T = [20 7]
            rng(seed); [s1, p1, c1] = CNO(10 * dim, T, lb, ub, dim, fobj);
            lbv = lb .* ones(1, dim); ubv = ub .* ones(1, dim);
            rng(seed); [x0, f0] = CNO_v1(fobj, lbv, ubv, 10 * dim * T);
            if ~(isequal(s1, f0) && isequal(p1, x0) && c1(end) == s1), same = false;
                say(sprintf('   differs: %s seed %d T %d', fun{j}, seed, T)); end
        end
    end
end
check(same, 'SearchAgents_no = 10*dim: bit-identical to v1.0.2 (13 functions x 3 seeds x 2 budgets); curve(end) = Best_score');
same = true;                                       % the call of version 1, CNO(fobj, lb, ub, maxEvals), still works
for j = [1 4 8 11 13]
    [lb, ub, dim, fobj] = Get_Functions_details(fun{j}); lbv = lb .* ones(1, dim); ubv = ub .* ones(1, dim);
    rng(j); [x1, f1, h1] = CNO(fobj, lbv, ubv, 3000); rng(j); [x0, f0, h0] = CNO_v1(fobj, lbv, ubv, 3000);
    same = same && isequal(x1, x0) && isequal(f1, f0) && isequal(h1, h0);
end
check(same, 'the call of version 1 gives the results of v1.0.2 bit for bit (5 functions)');

% 3. Evaluation count, convergence curve and bounds, checked with an independent log of every evaluation
logF = []; logX = [];
cases = {'F1', 30, 100; 'F8', 13, 50; 'F17', 20, 40; 'F23', 30, 30};
okCount = true; okCurve = true; okBounds = true;
for j = 1:size(cases, 1)
    [lb, ub, dim, fobj] = Get_Functions_details(cases{j, 1}); N = cases{j, 2}; T = cases{j, 3};
    logF = []; logX = zeros(0, dim);
    rng(j); [s, p, c] = CNO(N, T, lb, ub, dim, @logged);
    lbv = lb .* ones(1, dim); ubv = ub .* ones(1, dim);
    okCount = okCount && numel(logF) == N * T && numel(c) == T;
    runMin = cummin(logF);
    okCurve = okCurve && isequal(c, runMin(N:N:end)) && all(diff(c) <= 0) && s == min(logF);
    okBounds = okBounds && all(all(logX >= lbv & logX <= ubv)) && all(p >= lbv & p <= ubv);
end
check(okCount, 'fobj is evaluated exactly SearchAgents_no*Max_iter times; curve has Max_iter points');
check(okCurve, 'curve(t) = best of the first t*SearchAgents_no evaluations; non-increasing; Best_score = best value');
check(okBounds, 'every evaluated point and Best_pos lie within the bounds');

% 4. Scalar bounds and vector bounds give the same run; small budgets and dim = 1 work; wrong bounds give an error
f = @(x) sum((x - 1).^2);
rng(5); [s1, p1] = CNO(10, 20, -5, 5, 4, f); rng(5); [s2, p2] = CNO(10, 20, -5 * ones(1, 4), 5 * ones(1, 4), 4, f);
check(isequal(s1, s2) && isequal(p1, p2), 'scalar and vector bounds give the same run');
rng(1); [s, p, c] = CNO(2, 1, -5, 5, 30, f);             % 2 evaluations < first population (at least 4)
check(numel(c) == 1 && isfinite(s) && numel(p) == 30, 'budget smaller than the first population works');
rng(1); [s, p, c] = CNO(3, 50, -5, 5, 1, @(x) (x - 2)^2);
check(abs(p - 2) < 1e-3 && numel(c) == 50, 'dim = 1 works');
try
    CNO(10, 10, [0 0], [1 1], 3, f); check(false, 'wrong bounds length gives an error');
catch err
    check(strcmp(err.identifier, 'CNO:bounds'), 'wrong bounds length gives an error');
end

% 5. All 23 functions with the settings of the GWO code (30 agents, 500 iterations), 5 runs each
fstar = [0 0 0 0 0 0 0 -12569.4866 0 0 0 0 0 0.998004 0.000307486 -1.0316285 0.397887 3 -3.86278 -3.32237 ...
         -10.1532 -10.4029 -10.5364];
say('   function  best-known  median of 5 runs  best of 5 runs');
allFinite = true;
for k = 1:23
    name = sprintf('F%d', k); [lb, ub, dim, fobj] = Get_Functions_details(name); v = zeros(1, 5);
    for r = 1:5, rng(100 * k + r); v(r) = CNO(30, 500, lb, ub, dim, fobj); end
    allFinite = allFinite && all(isfinite(v));
    say(sprintf('   %-8s %12.6g %17.6g %15.6g', name, fstar(k), median(v), min(v)));
end
check(allFinite, 'all 23 functions run with 30 agents and 500 iterations');

% 6. The two main.m files run (in the base workspace, as a user runs them); pictures saved
check(runMain(kit, fullfile(out, 'main_23_functions.png')), 'main.m of "CNO for 23 functions" runs');
rmpath(kit); addpath(own);
check(runMain(own, fullfile(out, 'main_your_problem.png')), 'main.m of "CNO for your problem" runs');
rmpath(own); addpath(kit);

% 7. Values of F1-F23 at fixed random points, for the Python test
rows = [];
for k = 1:23
    [lb, ub, dim, fobj] = Get_Functions_details(sprintf('F%d', k)); rng(1000 + k);
    for r = 1:5
        x = (lb .* ones(1, dim)) + rand(1, dim) .* ((ub - lb) .* ones(1, dim));
        rows(end + 1, :) = [k, r, fobj(x), x, nan(1, 30 - dim)]; %#ok<AGROW>
    end
end
writematrix(rows, fullfile(here, 'f23_values_matlab.csv'));
check(size(rows, 1) == 115, 'f23_values_matlab.csv written (23 functions x 5 points)');

% 8. Engineering problems with the settings of the paper (10*dim agents, about 30,000 evaluations): every run feasible
%    and at the best-known cost (6 decimals); pressure vessel, where CNO also ends in other discrete designs (paper:
%    10 of 30 runs at the best-known cost, median 6090.526202): best of 10 runs not above that median. Then the
%    values at fixed points and at the designs found, for the Python test, and main.m.
rmpath(kit); addpath(eng);
names = {'welded_beam', 'pressure_vessel', 'spring', 'speed_reducer', 'three_bar_truss', 'cantilever_beam'};
say('   problem           best-known  runs  feasible  largest |cost - best-known|   best cost');
okEng = true; found = cell(1, 6);
for k = 1:6
    [lb, ub, dim, fobj, details, best] = Get_Engineering_details(names{k});
    N = 10 * dim; T = ceil(30000 / N); runs = 5 + 5 * strcmp(names{k}, 'pressure_vessel');
    v = zeros(1, runs); nFeas = 0; found{k} = zeros(runs, dim);
    for r = 1:runs
        rng(200 + r); [s, p] = CNO(N, T, lb, ub, dim, fobj); [F, f, ~, ~, ok] = details(p);
        nFeas = nFeas + (ok && F == s); v(r) = f; found{k}(r, :) = p;
    end
    if strcmp(names{k}, 'pressure_vessel'), good = min(v) <= 6090.526202 + 1e-6; else, good = max(abs(v - best)) <= 1e-6; end
    okEng = okEng && nFeas == runs && good;
    say(sprintf('   %-16s %12.6f %5d %6d/%d %26.2e %14.6f', names{k}, best, runs, nFeas, runs, max(abs(v - best)), min(v)));
end
check(okEng, 'engineering problems, settings of the paper: every run feasible, best-known cost reached');
fe = fopen(fullfile(here, 'eng_values_matlab.csv'), 'w'); nRows = 0;
for k = 1:6
    [lb, ub, dim, ~, details] = Get_Engineering_details(names{k}); w = ub - lb; rng(2000 + k);
    P = [lb + rand(200, dim) .* w; lb - 0.3 * w + rand(200, dim) .* (1.6 * w); lb; ub; found{k}];
    for i = 1:size(P, 1)
        [F, f, g] = details(P(i, :));
        row = [k, P(i, :), nan(1, 7 - dim), F, f, g, nan(1, 11 - numel(g))];
        fprintf(fe, [repmat('%.17g,', 1, numel(row) - 1) '%.17g\n'], row); nRows = nRows + 1;
    end
end
fclose(fe);
check(nRows == 6 * 402 + 35, 'eng_values_matlab.csv written (6 problems x 402 points + the 35 designs found)');
check(runMain(eng, fullfile(out, 'main_engineering.png')), 'main.m of "CNO for engineering problems" runs');
rmpath(eng); addpath(kit);

say(sprintf('passed %d, failed %d', nPass, nFail));
fclose(fid);
if nFail > 0, error('test_kit:failed', '%d test(s) failed', nFail); end

    function o = logged(x)
        o = fobj(x); logF(end + 1) = o; logX(end + 1, :) = x;
    end
    function check(cond, msg)
        if cond, nPass = nPass + 1; say(['PASS  ' msg]); else, nFail = nFail + 1; say(['FAIL  ' msg]); end
    end
    function say(msg)
        fprintf('%s\n', msg); fprintf(fid, '%s\n', msg);
    end
end

function ok = runMain(folder, png)
old = pwd; ok = false;
try
    cd(folder); evalin('base', 'run(''main.m'')');
    exportgraphics(gcf, png, 'Resolution', 150); close all; ok = true;
catch err
    fprintf('   error: %s\n', err.message);
end
cd(old);
end
