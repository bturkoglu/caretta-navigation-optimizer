%___________________________________________________________________________%
%  Caretta Navigation Optimizer (CNO) source codes version 2.0.0            %
%                                                                           %
%  Developed in MATLAB R2026b; no toolbox is needed                         %
%                                                                           %
%  Author and programmer: Bahaeddin Turkoglu                                %
%                                                                           %
%       Homepage: github.com/bturkoglu/caretta-navigation-optimizer         %
%       Software DOI: 10.5281/zenodo.25089220                               %
%                                                                           %
%   Paper: under review; it will be cited here when it is published.        %
%          Until then, please cite the software DOI above.                  %
%___________________________________________________________________________%

% If you use CNO, please cite the software (the paper will be added when it is published):
% B. Turkoglu, Caretta Navigation Optimizer (CNO), Zenodo, 2026, https://doi.org/10.5281/zenodo.25089220
%
% This file runs CNO on one of six engineering design problems with constraints, as in the experiments of CNO.
% Get_Engineering_details.m gives their cost, constraints and variable ranges, and how the constraints are handled.
% To run CNO: [Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj)

clear
close all
clc

Problem_name='welded_beam'; % welded_beam, pressure_vessel, spring, speed_reducer, three_bar_truss or cantilever_beam

% Load details of the selected problem
[lb,ub,dim,fobj,details,best_known]=Get_Engineering_details(Problem_name);

SearchAgents_no=10*dim; % Number of search agents: 10*dim, as in the paper

Max_iteration=ceil(30000/SearchAgents_no); % Number of iterations: about 30,000 evaluations, the budget of the paper

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
[F,cost,g,design,feasible]=details(Best_pos);

figure('Position',[500 500 660 290])
% Best design
subplot(1,2,1)
bar(design)
title(['Best design: ' strrep(Problem_name,'_',' ')])
xlabel('Design variable')
ylabel('Value')
box on

% Convergence curve
subplot(1,2,2)
semilogy(CNO_cg_curve,'Color','r')
title('Convergence curve of CNO')
xlabel('Iteration')
ylabel('Best score obtained so far')
axis tight
grid on
box on

disp(['The best design found by CNO is: ', num2str(design, 8)]);
disp(['Its cost is: ', num2str(cost, 10), '  (best known cost: ', num2str(best_known, 10), ')']);
if feasible
    disp('It meets every constraint.');
else
    disp('It violates a constraint or a variable range.');
end
disp(['Constraint values (each must be <= 0): ', num2str(g, 4)]);
