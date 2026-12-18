%___________________________________________________________________________%
%  Caretta Navigation Optimizer (CNO) source codes version 2.1.0            %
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

% Runs CNO on your own problem: write your function in ObjectiveFunction.m and set dim, lb and ub below

clear
close all
clc

fobj=@ObjectiveFunction;
dim=10;    % Number of variables
lb=-100;   % Lower bound: one number, or a vector of length dim
ub=100;    % Upper bound: one number, or a vector of length dim

SearchAgents_no=10*dim; % Number of search agents (10*dim, as in the paper)
Max_iteration=1000;     % Maximum number of iterations (fewer if your function is slow)

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);

figure('Position',[500 500 660 290])
% Best solution
subplot(1,2,1)
bar(Best_pos)
title('Best solution')
xlabel('Variable')
ylabel('Value')
box on

% Convergence curve (log scale if all values are positive)
subplot(1,2,2)
if all(CNO_cg_curve>0)
    semilogy(CNO_cg_curve,'Color','r')
else
    plot(CNO_cg_curve,'Color','r')
end
title('Convergence curve')
xlabel('Iteration')
ylabel('Best score obtained so far')
axis tight
grid on
box on

disp(['The best solution obtained by CNO is: ', num2str(Best_pos)]);
disp(['The best value of the objective function found by CNO is: ', num2str(Best_score)]);
