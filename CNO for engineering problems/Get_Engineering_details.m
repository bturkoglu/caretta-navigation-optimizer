%___________________________________________________________________________%
%  Caretta Navigation Optimizer (CNO) source codes version 2.2.0            %
%                                                                           %
%  Developed in MATLAB R2026b                                               %
%                                                                           %
%  Author and programmer: Bahaeddin Turkoglu                                %
%                                                                           %
%       Homepage: github.com/bturkoglu/caretta-navigation-optimizer         %
%       DOI: 10.5281/zenodo.25089220                                        %
%                                                                           %
%   Main paper: under review (until it is published, please cite the DOI)  %
%___________________________________________________________________________%

% Details of six engineering design problems with constraints:
%   [lb,ub,dim,fobj,details,best_known]=Get_Engineering_details(Problem_name)
% Problem_name: 'welded_beam', 'pressure_vessel', 'spring', 'speed_reducer', 'three_bar_truss' or 'cantilever_beam'.
% fobj(x) is the cost f(x) when x meets every constraint g(x) <= 0 and lies within the bounds. Otherwise it is U plus the
% total violation, where U is larger than any cost, so a feasible design always beats an infeasible one (Deb's rule).
% details(x) returns [F,f,g,design,feasible]; best_known is the best cost known for the problem.

function [lb,ub,dim,fobj,details,best_known] = Get_Engineering_details(Problem_name)

switch Problem_name
    case 'welded_beam'
        fn = @welded_beam;     lb = [0.1 0.1 0.1 0.1];          ub = [2 10 10 2];                U = 1e2; best_known = 1.724852;
    case 'pressure_vessel'
        fn = @pressure_vessel; lb = [0.0625 0.0625 10 10];      ub = [99*0.0625 99*0.0625 200 200]; U = 1e6; best_known = 6059.714335;
    case 'spring'
        fn = @spring;          lb = [0.05 0.25 2];              ub = [2 1.3 15];                 U = 1e2; best_known = 0.012665;
    case 'speed_reducer'
        fn = @speed_reducer;   lb = [2.6 0.7 17 7.3 7.8 2.9 5]; ub = [3.6 0.8 28 8.3 8.3 3.9 5.5]; U = 1e4; best_known = 2996.348165;
    case 'three_bar_truss'
        fn = @three_bar_truss; lb = [0 0];                      ub = [1 1];                      U = 1e3; best_known = 263.895843;
    case 'cantilever_beam'
        fn = @cantilever_beam; lb = 0.01 * ones(1, 5);          ub = 100 * ones(1, 5);           U = 1e2; best_known = 1.339956;
    otherwise
        error('Get_Engineering_details:name', ['Problem_name must be welded_beam, pressure_vessel, spring, ', ...
              'speed_reducer, three_bar_truss or cantilever_beam.']);
end
dim = numel(lb);
fobj = @(x) deb_rule(fn, x, lb, ub, U);
details = @(x) deb_rule(fn, x, lb, ub, U);
end

function [F, f, g, design, feasible] = deb_rule(fn, x, lb, ub, U)
% Deb's rule as one number
VMAX = 1e12;                                     % upper limit of the violation
x = x(:)';
if any(isnan(x)), vb = inf; else, vb = sum(max(lb - x, 0) + max(x - ub, 0)); end
if vb > 0, x = min(max(x, lb), ub); end         % a point outside the bounds is evaluated at the nearest point inside
[f, g, design] = fn(x);
feasible = vb == 0 && all(g <= 0) && isfinite(f);
if feasible
    F = f;
else
    gv = max(g, 0); gv(isnan(g)) = NaN;         % max would drop NaN values; keep them
    v = sum(gv) + vb;
    if ~(v < VMAX), v = VMAX; end               % NaN or inf: use the upper limit
    F = U + v;
end
end

% Welded beam, x = [h, l, t, b] (inch); Coello Coello (2000), Computers in Industry 41, 113-127
function [f, g, x] = welded_beam(x)
h = x(1); l = x(2); t = x(3); b = x(4);
P = 6000; L = 14; E = 30e6; G = 12e6;
t1 = P / (sqrt(2) * h * l);
M = P * (L + l / 2);
R = sqrt(l * l / 4 + ((h + t) / 2)^2);
J = 2 * (sqrt(2) * h * l * (l * l / 12 + ((h + t) / 2)^2));
t2 = M * R / J;
tau = sqrt(t1 * t1 + 2 * t1 * t2 * l / (2 * R) + t2 * t2);
sigma = 6 * P * L / (b * t * t);
delta = 4 * P * L^3 / (E * t^3 * b);
Pc = 4.013 * E * sqrt(t * t * b^6 / 36) / (L * L) * (1 - t / (2 * L) * sqrt(E / (4 * G)));
f = 1.10471 * h * h * l + 0.04811 * t * b * (14 + l);
g = [tau - 13600, sigma - 30000, delta - 0.25, h - b, P - Pc, 0.125 - h, ...
     1.10471 * h * h + 0.04811 * t * b * (14 + l) - 5];
end

% Pressure vessel, x = [Ts, Th, R, L] (inch); Kannan & Kramer (1994), J. Mech. Des. 116, 405-411
% Ts and Th are rounded to the nearest multiple of 0.0625 inch (1 to 99 multiples)
function [f, g, x] = pressure_vessel(x)
x(1:2) = min(max(round_half_even(x(1:2) / 0.0625), 1), 99) * 0.0625;
ts = x(1); th = x(2); r = x(3); l = x(4);
f = 0.6224 * ts * r * l + 1.7781 * th * r * r + 3.1661 * ts * ts * l + 19.84 * ts * ts * r;
g = [-ts + 0.0193 * r, -th + 0.00954 * r, -pi * r * r * l - 4 / 3 * pi * r^3 + 1296000, l - 240];
end

% Tension/compression spring, x = [d, D, N]: wire diameter, coil diameter (inch), number of coils; Arora (1989)
function [f, g, x] = spring(x)
d = x(1); D = x(2); N = x(3);
f = (N + 2) * D * d * d;
g = [1 - D^3 * N / (71785 * d^4), ...
     (4 * D * D - d * D) / (12566 * (D * d^3 - d^4)) + 1 / (5108 * d * d) - 1, ...
     1 - 140.45 * d / (D * D * N), ...
     (d + D) / 1.5 - 1];
end

% Speed reducer, x = [b, m, z, l1, l2, d1, d2]; Golinski (1973), with 7.8 <= l2 <= 8.3 as in Gandomi et al. (2013)
% The number of teeth z is treated as a continuous variable
function [f, g, x] = speed_reducer(x)
b = x(1); m = x(2); z = x(3); l1 = x(4); l2 = x(5); d1 = x(6); d2 = x(7);
f = (0.7854 * b * m * m * (3.3333 * z * z + 14.9334 * z - 43.0934) - 1.508 * b * (d1 * d1 + d2 * d2) ...
     + 7.4777 * (d1^3 + d2^3) + 0.7854 * (l1 * d1 * d1 + l2 * d2 * d2));
g = [27 / (b * m * m * z) - 1, ...
     397.5 / (b * m * m * z * z) - 1, ...
     1.93 * l1^3 / (m * z * d1^4) - 1, ...
     1.93 * l2^3 / (m * z * d2^4) - 1, ...
     sqrt((745 * l1 / (m * z))^2 + 16.9e6) / (110 * d1^3) - 1, ...
     sqrt((745 * l2 / (m * z))^2 + 157.5e6) / (85 * d2^3) - 1, ...
     m * z / 40 - 1, ...
     5 * m / b - 1, ...
     b / (12 * m) - 1, ...
     (1.5 * d1 + 1.9) / l1 - 1, ...
     (1.1 * d2 + 1.9) / l2 - 1];
end

% Three-bar truss, x = [A1, A2] (cm^2); Ray & Saini (2001); l = 100 cm, P = 2 kN/cm^2, sigma = 2 kN/cm^2
function [f, g, x] = three_bar_truss(x)
a1 = x(1); a2 = x(2);
P = 2; S = 2;
den = sqrt(2) * a1 * a1 + 2 * a1 * a2;
f = (2 * sqrt(2) * a1 + a2) * 100;
g = [(sqrt(2) * a1 + a2) / den * P - S, a2 / den * P - S, 1 / (sqrt(2) * a2 + a1) * P - S];
end

% Cantilever beam of five hollow square blocks, x = [x1, ..., x5]; Chickermane & Gea (1996)
function [f, g, x] = cantilever_beam(x)
f = 0.0624 * sum(x);
c = [61 37 19 7 1];
g = sum(c ./ x.^3) - 1;
end

% Round to the nearest integer; a tie goes to the even one
function y = round_half_even(x)
y = round(x);
h = abs(x - fix(x)) == 0.5;
y(h) = 2 * round(x(h) / 2);
end
