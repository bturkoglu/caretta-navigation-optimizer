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
% This file runs CNO on one of the 23 classical test functions (F1 to F23) of the GWO paper, with the same
% Get_Functions_details.m and func_plot.m as the GWO code of S. Mirjalili (see license_Mirjalili.txt).
% To run CNO: [Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj)

clear
close all
clc

Function_name='F10'; % Name of the test function that can be from F1 to F23

% Load details of the selected benchmark function
[lb,ub,dim,fobj]=Get_Functions_details(Function_name);

SearchAgents_no=10*dim; % Number of search agents: 10*dim, as in the paper

Max_iteration=1000; % Maximum number of iterations: 10*dim*1000 = 10000*dim evaluations, the CEC 2017 budget of the paper

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);

figure('Position',[500 500 660 290])
% Draw the search space
subplot(1,2,1);
func_plot(Function_name);
title('Parameter space')
xlabel('x_1');
ylabel('x_2');
zlabel([Function_name,'( x_1 , x_2 )'])

% Draw the convergence curve (log scale when all values are positive)
subplot(1,2,2);
if all(CNO_cg_curve > 0)
    semilogy(CNO_cg_curve,'Color','r')
else
    plot(CNO_cg_curve,'Color','r')
end
title('Objective space')
xlabel('Iteration');
ylabel('Best score obtained so far');

axis tight
grid on
box on
legend('CNO')

disp(['The best solution obtained by CNO is: ', num2str(Best_pos)]);
disp(['The best value of the objective function found by CNO is: ', num2str(Best_score)]);
