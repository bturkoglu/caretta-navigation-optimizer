% demo_CNO  Runs CNO on two test functions, prints the results and plots the two curves.
%
%   1) shifted sphere       f(x) = sum (x - o).^2
%   2) shifted Rastrigin    f(x) = sum ((x - o).^2 - 10 cos(2 pi (x - o)) + 10)
%
% Both have the minimum 0 at x = o. Run this file from the folder that holds CNO.m.

dim = 10;                                    % number of variables
maxEvals = 10000 * dim;                      % number of function evaluations
lb = -100 * ones(1, dim);                    % lower bounds (one per variable)
ub = 100 * ones(1, dim);                     % upper bounds

rng(1);                                      % seed of the random numbers: the demo prints the same numbers every time
o = linspace(-30, 30, dim);                  % place of the minimum

funs = {@(x) sum((x - o).^2), ...
        @(x) sum((x - o).^2 - 10 * cos(2 * pi * (x - o)) + 10)};
names = {'Shifted sphere', 'Shifted Rastrigin'};
colors = {[0.12 0.44 0.82], [0.91 0.38 0.17]};

figure('Color', 'w');
for j = 1:2
    [bestX, bestF, history] = CNO(funs{j}, lb, ub, maxEvals);
    fprintf('%-20s best value %.3e, distance to the minimum %.3e, %d evaluations\n', ...
            [names{j} ':'], bestF, norm(bestX - o), history(end, 1));
    semilogy(history(:, 1), max(history(:, 2), 1e-300), 'Color', colors{j}, 'LineWidth', 1.2);
    hold on
end
hold off
xlabel('Function evaluations');
ylabel('Best value');
legend(names, 'Location', 'northeast');
title(sprintf('CNO, %d variables', dim));
box off
