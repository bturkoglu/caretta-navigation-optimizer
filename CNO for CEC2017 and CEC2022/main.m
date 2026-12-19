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

% Runs CNO on one function of the CEC 2017 or CEC 2022 test suite, with the number of evaluations of the suite, and
% draws the convergence curve. The first run downloads the data files of the suite (see Get_CEC_details.m).

clear
close all
clc

Suite='CEC2017'; % CEC2017 or CEC2022
F=5;             % Function: 1 and 3 to 30 for CEC2017 (F2 was removed from the suite), 1 to 12 for CEC2022
dim=10;          % Number of variables: 10, 30, 50 or 100 for CEC2017; 10 or 20 for CEC2022

% Load details of the selected function
[lb,ub,fobj,f_opt,max_FEs]=Get_CEC_details(Suite,F,dim);

SearchAgents_no=10*dim;                       % Number of search agents (10*dim, as in the paper)
Max_iteration=floor(max_FEs/SearchAgents_no); % Number of iterations: the evaluations of the suite (10,000*dim on CEC2017)

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
Error=Best_score-f_opt;                       % The CEC rules count an error below 1e-8 as 0

figure('Position',[500 500 400 290])
semilogy(max(CNO_cg_curve-f_opt,1e-8),'Color','r')
title([Suite,' F',num2str(F),', dim = ',num2str(dim)])
xlabel('Iteration');
ylabel('Error of the best value so far');
axis tight
grid on
box on
legend('CNO')

disp(['The best solution obtained by CNO is: ', num2str(Best_pos)]);
disp(['The best value of the objective function found by CNO is: ', num2str(Best_score,10)]);
disp(['Its error (best value minus the optimum ', num2str(f_opt), ') is: ', num2str(Error)]);
