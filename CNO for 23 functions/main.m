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

% Runs CNO on one of the 23 test functions F1 to F23 and draws the function and the convergence curve

clear
close all
clc

Function_name='F10'; % Name of the test function, from F1 to F23

% Load details of the selected benchmark function
[lb,ub,dim,fobj]=Get_Functions_details(Function_name);

SearchAgents_no=10*dim; % Number of search agents (10*dim, as in the paper)
Max_iteration=1000;     % Maximum number of iterations

[Best_score,Best_pos,CNO_cg_curve]=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);

figure('Position',[500 500 660 290])
% Draw search space
subplot(1,2,1);
func_plot(Function_name);
title('Parameter space')
xlabel('x_1');
ylabel('x_2');
zlabel([Function_name,'( x_1 , x_2 )'])

% Draw objective space (log scale if all values are positive)
subplot(1,2,2);
if all(CNO_cg_curve>0)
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
