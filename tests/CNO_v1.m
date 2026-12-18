function [bestX, bestF, history] = CNO_v1(fobj, lb, ub, maxEvals)
% CNO  Caretta Navigation Optimizer: minimises a function over a box. No parameter to tune.
%
%   [bestX, bestF, history] = CNO(fobj, lb, ub, maxEvals)
%
%   fobj      function handle; takes a 1-by-D row vector, returns one number
%   lb, ub    lower and upper bounds of the D variables (vectors of length D)
%   maxEvals  number of evaluations of fobj (the budget)
%   bestX     best point found (1-by-D), bestF its value
%   history   one row per generation: [evaluations used, best value so far]
%
%   Example (Rosenbrock's function, 10 variables):
%       f = @(x) sum(100*(x(2:end) - x(1:end-1).^2).^2 + (1 - x(1:end-1)).^2);
%       [x, fx] = CNO(f, -30*ones(1,10), 30*ones(1,10), 100000);
%
%   One move of a point x:
%     map      g = a random point among the best 10 % of the population          (where to go)
%     compass  U = orthonormal basis of k random difference vectors of the
%                  population, k random in 1 .. ceil(D/2)                         (which ways one can move)
%     step     s = 2 F U U' (g - x) + F c                                        (the part of the pull along
%                                                                                 these ways, plus the current c)
%     mask     each coordinate of s is kept with probability CR, one always
%     bounds   a coordinate outside the box is set halfway between x and the bound
%     the new point replaces x if it is not worse.
%   Current c: the mean of the successful steps of the previous generation, each weighted by
%   the improvement it brought. Two ways to read the map: compass first (project, then mask) or
%   coordinates first (mask, then project on the kept coordinates only). A move takes the second
%   way with probability p, learned from the success rates of the two ways (rule of succession)
%   in a memory like those of F and CR. F and CR are drawn around values remembered from
%   successful moves (success-history memory of SHADE); the population shrinks linearly from
%   10 D to 4 points (as in L-SHADE).
%
%   This file follows the Python reference implementation (cno.py) line by line. The two
%   use different random number generators, so their runs agree statistically, not digit by digit.

H = 5;            % length of the memories of F, CR and p
TOP = 0.1;        % the guide is drawn from this share of the best points (at least 2)
N0_PER_D = 10;    % first population: 10 points per variable
N_MIN = 4;        % last population

lb = lb(:)'; ub = ub(:)'; D = numel(lb);
N0 = max(N_MIN, N0_PER_D * D); N = N0;
P = repmat(lb, N, 1) + rand(N, D) .* repmat(ub - lb, N, 1);
fit = inf(N, 1); evals = 0; bestF = inf; bestX = P(1, :); history = zeros(0, 2);
for i = 1:N
    if evals >= maxEvals, break; end
    fit(i) = fobj(P(i, :)); evals = evals + 1;
    if fit(i) < bestF, bestF = fit(i); bestX = P(i, :); end
end
M_F = 0.5 * ones(1, H); M_CR = 0.5 * ones(1, H); M_P = 0.5 * ones(1, H); pos = 1;
c = zeros(1, D);                                   % the current

while evals < maxEvals
    [~, order] = sort(fit);
    S_F = []; S_CR = []; gain = []; steps = zeros(0, D);
    tries = [0 0]; wins = [0 0];                   % way 1 = compass first, way 2 = coordinates first
    for i = 1:N
        if evals >= maxEvals, break; end
        x = P(i, :);
        others = [1:i-1, i+1:N];
        % map: a guide among the best points
        top = order(1:max(2, ceil(TOP * N)))'; top = top(top ~= i);
        g = P(top(randi(numel(top))), :);
        % compass: directions in which the population is spread
        k = min([randi(ceil(D / 2)), N - 1, D]);
        V = zeros(D, k);
        for m = 1:k
            ab = others(randperm(N - 1, 2));
            V(:, m) = (P(ab(1), :) - P(ab(2), :))';
        end
        % step factor F, mask rate CR and the way of reading the map, from the memories
        h = randi(H);
        coordFirst = rand < M_P(h);
        F = 0;
        while F <= 0, F = M_F(h) + 0.1 * tan(pi * (rand - 0.5)); end
        F = min(F, 1);
        CR = min(1, max(0, M_CR(h) + 0.1 * randn));
        keep = rand(1, D) < CR; keep(randi(D)) = true;
        d = g - x;
        if ~coordFirst                             % compass first: project, then mask
            U = basis(V);
            if isempty(U), s = zeros(1, D); else, s = 2 * F * (U * (U' * d'))'; end
        else                                       % coordinates first: project on the kept coordinates only
            U = basis(V(keep, :)); s = zeros(1, D);
            if ~isempty(U), s(keep) = 2 * F * (U * (U' * d(keep)'))'; end
        end
        s = s + F * c;
        s(~keep) = 0;
        % new point, bounds, selection
        y = x + s;
        low = y < lb;  y(low) = (x(low) + lb(low)) / 2;
        high = y > ub; y(high) = (x(high) + ub(high)) / 2;
        fy = fobj(y); evals = evals + 1;
        if fy < bestF, bestF = fy; bestX = y; end
        way = coordFirst + 1; tries(way) = tries(way) + 1; wins(way) = wins(way) + (fy < fit(i));
        if fy < fit(i)
            S_F(end+1) = F; S_CR(end+1) = CR; gain(end+1) = fit(i) - fy; steps(end+1, :) = y - x; %#ok<AGROW>
        end
        if fy <= fit(i), P(i, :) = y; fit(i) = fy; end
    end
    history(end+1, :) = [evals, bestF]; %#ok<AGROW>
    % shrink the population
    nNew = max(N_MIN, roundHalfEven(N0 + (N_MIN - N0) * min(1, evals / maxEvals)));
    if nNew < N
        [~, idx] = sort(fit); idx = idx(1:nNew);
        P = P(idx, :); fit = fit(idx); N = nNew;
    end
    % the current of the next generation
    if isempty(gain), c = zeros(1, D); else, c = (gain * steps) / sum(gain); end
    % remember what worked (weighted Lehmer means; rule of succession for the way of reading the map)
    if ~isempty(S_F)
        w = gain / sum(gain);
        M_F(pos) = sum(w .* S_F.^2) / sum(w .* S_F);
        if sum(w .* S_CR) > 0, M_CR(pos) = sum(w .* S_CR.^2) / sum(w .* S_CR); else, M_CR(pos) = 0; end
        q = (wins + 1) ./ (tries + 2); M_P(pos) = q(2) / sum(q);
        pos = mod(pos, H) + 1;
    end
end
end


function U = basis(V)
% Orthonormal basis of the columns of V (thin QR); columns that add no new direction are dropped.
[Q, R] = qr(V, 0);
r = min(size(R)); dR = abs(R(sub2ind(size(R), 1:r, 1:r)));     % diagonal of R (diag() of a row vector would build a matrix)
U = Q(:, dR > 1e-12 * max(1, max(abs(R(:)))));
end


function r = roundHalfEven(v)
% Rounds to the nearest whole number; a tie goes to the even one (as Python does).
r = round(v);
if abs(v - fix(v)) == 0.5, r = 2 * round(v / 2); end
end
