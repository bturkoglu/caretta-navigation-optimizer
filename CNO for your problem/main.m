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
% This file runs CNO on your own problem. Write your objective function in ObjectiveFunction.m and set the number of
% variables and the bounds below.
% To run CNO: [Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj)

clear
close all
clc

% Define your objective function's details here
fobj=@ObjectiveFunction;
dim=10;          % number of variables
lb=-100;         % lower bound: one number for all variables, or a vector of length dim
ub=100;          % upper bound: one number for all variables, or a vector of length dim

% Number of search agents (10*dim, as in the paper) and of iterations. CNO makes SearchAgents_no*Max_iteration
% evaluations of your function: take fewer iterations if it is slow.
SearchAgents_no=10*dim;
Max_iteration=1000;

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);

figure('Position',[500 500 660 290])
% Best values of the decision variables
subplot(1,2,1)
bar(Best_pos)
title('Best solution')
xlabel('Decision variable')
ylabel('Best value')
box on

% Convergence curve (log scale when all values are positive)
subplot(1,2,2)
if all(CNO_cg_curve > 0)
    semilogy(CNO_cg_curve,'Color','r')
else
    plot(CNO_cg_curve,'Color','r')
end
title('Convergence curve of CNO')
xlabel('Iteration')
ylabel('Best score obtained so far')
axis tight
grid on
box on

disp(['The best solution obtained by CNO is: ', num2str(Best_pos)]);
disp(['The best value of the objective function found by CNO is: ', num2str(Best_score)]);
