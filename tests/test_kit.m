function test_kit()
% Tests of CNO in MATLAB. Run from this folder:  test_kit
% It also writes f23_values_matlab.csv, eng_values_matlab.csv and cec_values_matlab.csv, which the Python test reads,
% and pictures into tests/out.
here = fileparts(mfilename('fullpath')); root = fileparts(here);
kit = fullfile(root, 'CNO for 23 functions'); own = fullfile(root, 'CNO for your problem');
eng = fullfile(root, 'CNO for engineering problems'); cec = fullfile(root, 'CNO for CEC2017 and CEC2022');
out = fullfile(here, 'out'); if ~exist(out, 'dir'), mkdir(out); end
addpath(here); addpath(kit);
nPass = 0; nFail = 0;
fid = fopen(fullfile(out, 'kit_results.txt'), 'w');
say(sprintf('MATLAB %s', version));

% 1. The four folders have the same CNO.m
code = fileread(fullfile(kit, 'CNO.m'));
check(strcmp(code, fileread(fullfile(own, 'CNO.m'))) && strcmp(code, fileread(fullfile(eng, 'CNO.m'))) && ...
      strcmp(code, fileread(fullfile(cec, 'CNO.m'))), 'the four folders have the same CNO.m');

% 2. With SearchAgents_no = 10*dim, CNO gives exactly the runs of version 1.0.2, the code of the paper (CNO_v1.m):
%    the same best value, best position and convergence curve (13 functions, 3 seeds, 2 budgets)
fun = {'F1','F5','F7','F8','F9','F10','F12','F14','F15','F17','F19','F21','F23'};
same = true;
for j = 1:numel(fun)
    [lb, ub, dim, fobj] = Get_Functions_details(fun{j});
    for seed = 1:3
        for T = [20 7]
            N = 10 * dim;
            rng(seed); [s1, p1, c1] = CNO(N, T, lb, ub, dim, fobj);
            cnt = 0; best = inf; c0 = zeros(1, T);
            rng(seed); [x0, f0] = CNO_v1(@counted, lb .* ones(1, dim), ub .* ones(1, dim), N * T);
            if ~(isequal(s1, f0) && isequal(p1, x0) && isequal(c1, c0)), same = false;
                say(sprintf('   differs: %s seed %d T %d', fun{j}, seed, T)); end
        end
    end
end
check(same, 'SearchAgents_no = 10*dim gives exactly the runs of version 1.0.2 (78 runs)');

% 3. Number of evaluations, convergence curve and bounds, checked with a log of every evaluation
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
check(okCount, 'fobj is evaluated SearchAgents_no*Max_iter times; the curve has Max_iter points');
check(okCurve, 'curve(t) is the best value of the first t*SearchAgents_no evaluations');
check(okBounds, 'every evaluated point lies within the bounds');

% 4. Bounds given as numbers, rows or columns give the same run; small budgets and dim = 1 work
f = @(x) sum((x - 1).^2);
rng(5); [s1, p1] = CNO(10, 20, -5, 5, 4, f);
rng(5); [s2, p2] = CNO(10, 20, -5 * ones(1, 4), 5 * ones(1, 4), 4, f);
rng(5); [s3, p3] = CNO(10, 20, -5 * ones(4, 1), 5 * ones(4, 1), 4, f);
check(isequal(s1, s2, s3) && isequal(p1, p2, p3), 'bounds as numbers, rows or columns give the same run');
rng(1); [s, p, c] = CNO(2, 1, -5, 5, 30, f);
check(numel(c) == 1 && isfinite(s) && numel(p) == 30, 'a budget smaller than the population works');
rng(1); [s, p, c] = CNO(3, 50, -5, 5, 1, @(x) (x - 2)^2);
check(abs(p - 2) < 1e-3 && numel(c) == 50, 'dim = 1 works');

% 5. All 23 functions run (30 agents, 500 iterations, 5 runs each)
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
check(allFinite, 'all 23 functions run');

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

% 8. Engineering problems with the settings of the paper (10*dim agents, about 30,000 evaluations): every run is
%    feasible and reaches the best-known cost (6 decimals). Pressure vessel: the best of 10 runs is not above
%    6090.526202, the median of the 30 runs in the paper. Then the values for the Python test, and main.m.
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

% 9. CEC 2017 and CEC 2022 (the first call downloads the data files): every function takes its optimum value at its
%    optimum, the first shift vector (F9 of CEC 2017: where M*(x-o) = 1), for every dim; values at fixed random points
%    for the Python test; main.m runs
rmpath(kit); addpath(cec);
suites = {'CEC2017', [1 3:30], [10 30 50 100]; 'CEC2022', 1:12, [10 20]};
worst = 0; rows = [];
for s = 1:2
    for D = suites{s, 3}
        for F = suites{s, 2}
            [~, ~, fobj, f_opt] = Get_CEC_details(suites{s, 1}, F, D);
            folder = fullfile(cec, [lower(suites{s, 1}) '_data']);
            o = numbersOf(fullfile(folder, sprintf('shift_data_%d.txt', F)), true); o = o(1:D);
            if s == 1 && F == 9
                v = numbersOf(fullfile(folder, sprintf('M_9_D%d.txt', D)), false);
                o = o + reshape(v(1:D * D), D, D)' \ ones(D, 1);
            end
            worst = max(worst, abs(fobj(o) - f_opt));
            if D <= 20
                rng(3000 + 100 * s + F);
                for r = 1:3
                    x = -100 + 200 * rand(1, D);
                    rows(end + 1, :) = [2017 + 5 * (s - 1), F, D, fobj(x), x, nan(1, 20 - D)]; %#ok<AGROW>
                end
            end
        end
    end
end
say(sprintf('   largest |f(optimum) - optimum value| over the 140 CEC functions and dims: %.2e', worst));
check(worst <= 1e-8, 'every CEC function takes its optimum value at its optimum (29 + 12 functions, all dims)');
fc = fopen(fullfile(here, 'cec_values_matlab.csv'), 'w');
for i = 1:size(rows, 1), fprintf(fc, [repmat('%.17g,', 1, size(rows, 2) - 1) '%.17g\n'], rows(i, :)); end
fclose(fc);
check(size(rows, 1) == 3 * (29 + 12 * 2), 'cec_values_matlab.csv written (3 points per function, dim 10 and 20)');
check(runMain(cec, fullfile(out, 'main_cec.png')), 'main.m of "CNO for CEC2017 and CEC2022" runs');
rmpath(cec); addpath(kit);

say(sprintf('passed %d, failed %d', nPass, nFail));
fclose(fid);
if nFail > 0, error('test_kit:failed', '%d test(s) failed', nFail); end

    function o = logged(x)
        o = fobj(x); logF(end + 1) = o; logX(end + 1, :) = x;
    end
    function o = counted(x)                     % fobj that also records the convergence curve of a run
        o = fobj(x); cnt = cnt + 1; if o < best, best = o; end
        if mod(cnt, N) == 0, c0(cnt / N) = best; end
    end
    function check(cond, msg)
        if cond, nPass = nPass + 1; say(['PASS  ' msg]); else, nFail = nFail + 1; say(['FAIL  ' msg]); end
    end
    function say(msg)
        fprintf('%s\n', msg); fprintf(fid, '%s\n', msg);
    end
end

function v = numbersOf(file, firstLineOnly)
fid = fopen(file, 'r');
if firstLineOnly, v = sscanf(fgetl(fid), '%f'); else, v = fscanf(fid, '%f'); end
fclose(fid);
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
