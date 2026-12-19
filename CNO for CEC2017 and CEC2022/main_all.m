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

% Runs CNO on every function of the CEC 2017 or CEC 2022 test suite, several runs each, with the number of evaluations
% of the suite, and writes the mean, standard deviation, best, median and worst error of each function to a CSV file.
% One run with dim = 10 takes a few seconds, so the 51 runs of the 29 CEC2017 functions take about an hour on a laptop.
% With the Parallel Computing Toolbox, parfor in place of the inner for runs the runs in parallel.

clear
clc

Suite='CEC2017'; % CEC2017 or CEC2022
dim=10;          % Number of variables: 10, 30, 50 or 100 for CEC2017; 10 or 20 for CEC2022
Runs=51;         % Number of runs of each function: the CEC rules ask for 51 (CEC2017) or 30 (CEC2022)

if strcmpi(Suite,'CEC2017'), Functions=[1 3:30]; else, Functions=1:12; end
Errors=zeros(numel(Functions),Runs);
for i=1:numel(Functions)
    [lb,ub,fobj,f_opt,max_FEs]=Get_CEC_details(Suite,Functions(i),dim);
    SearchAgents_no=10*dim;                       % Number of search agents (10*dim, as in the paper)
    Max_iteration=floor(max_FEs/SearchAgents_no); % Number of iterations: the evaluations of the suite
    for r=1:Runs
        rng(r);                                   % Run r uses the seed r, so the table can be repeated
        Best_score=CNO(SearchAgents_no,Max_iteration,lb,ub,dim,fobj);
        Errors(i,r)=Best_score-f_opt;
    end
    fprintf('F%d: mean error %.4g\n',Functions(i),mean(Errors(i,:)));
end
Errors(Errors<1e-8)=0;                            % The CEC rules count an error below 1e-8 as 0

Results=table(Functions',mean(Errors,2),std(Errors,0,2),min(Errors,[],2),median(Errors,2),max(Errors,[],2), ...
              'VariableNames',{'Function','Mean','Std','Best','Median','Worst'});
disp(Results)
writetable(Results,['CNO_',upper(Suite),'_D',num2str(dim),'.csv']);
disp(['The table is in CNO_',upper(Suite),'_D',num2str(dim),'.csv']);
