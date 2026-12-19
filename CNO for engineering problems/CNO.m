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

% Caretta Navigation Optimizer
% fobj: function to minimise, dim: number of variables, lb and ub: lower and upper bounds
% SearchAgents_no: population size at the start (10*dim in the paper); it decreases to 4 during the run
% Max_iter: number of iterations; fobj is evaluated SearchAgents_no*Max_iter times
function [Best_score,Best_pos,Convergence_curve]=CNO(SearchAgents_no,Max_iter,lb,ub,dim,fobj)

H=5;      % size of the memories of F, CR and p
N_min=4;  % population size at the end of the run

if isscalar(lb), lb=lb*ones(1,dim); end
if isscalar(ub), ub=ub*ones(1,dim); end
lb=lb(:)'; ub=ub(:)';

Max_evals=SearchAgents_no*Max_iter;
N0=max(N_min,round(SearchAgents_no));
N=N0;

% Initialize the positions of search agents
Positions=lb+rand(N,dim).*(ub-lb);
Fitness=inf(N,1);
Best_score=inf;
Best_pos=Positions(1,:);
Convergence_curve=zeros(1,Max_iter);
evals=0;
for i=1:N
    if evals>=Max_evals, break; end
    Fitness(i)=fobj(Positions(i,:));
    evals=evals+1;
    if Fitness(i)<Best_score, Best_score=Fitness(i); Best_pos=Positions(i,:); end
    if mod(evals,SearchAgents_no)==0, Convergence_curve(evals/SearchAgents_no)=Best_score; end
end

% Memories of the F, CR and p values that worked, and the ocean current
M_F=0.5*ones(1,H); M_CR=0.5*ones(1,H); M_p=0.5*ones(1,H); mem=1;
current=zeros(1,dim);

% Main loop
while evals<Max_evals
    [~,order]=sort(Fitness);
    S_F=[]; S_CR=[]; gain=[]; steps=zeros(0,dim);  % successful moves of this iteration
    tries=[0 0]; wins=[0 0];                       % moves and successes of the two ways
    for i=1:N
        if evals>=Max_evals, break; end
        x=Positions(i,:);
        others=[1:i-1,i+1:N];

        % Map: the guide is a random agent among the best 10% (at least 2)
        top=order(1:max(2,ceil(0.1*N)))';
        top=top(top~=i);
        guide=Positions(top(randi(numel(top))),:);

        % Compass: differences of k random pairs of agents
        k=min([randi(ceil(dim/2)),N-1,dim]);
        V=zeros(dim,k);
        for m=1:k
            ab=others(randperm(N-1,2));
            V(:,m)=(Positions(ab(1),:)-Positions(ab(2),:))';
        end

        % F, CR and the way of reading the map, drawn from the memories
        h=randi(H);
        way2=rand<M_p(h);
        F=0;
        while F<=0, F=M_F(h)+0.1*tan(pi*(rand-0.5)); end   % Cauchy distribution
        F=min(F,1);
        CR=min(1,max(0,M_CR(h)+0.1*randn));                % normal distribution
        keep=rand(1,dim)<CR;                                % the coordinates that move
        keep(randi(dim))=true;

        % Step: the pull toward the guide, projected on the compass directions, plus the current
        pull=guide-x;
        if ~way2      % way 1: project on all coordinates
            U=basis(V);
            if isempty(U), step=zeros(1,dim); else, step=2*F*(U*(U'*pull'))'; end
        else          % way 2: project on the moving coordinates only
            U=basis(V(keep,:));
            step=zeros(1,dim);
            if ~isempty(U), step(keep)=2*F*(U*(U'*pull(keep)'))'; end
        end
        step=step+F*current;
        step(~keep)=0;

        % New position; a coordinate that leaves the bounds stops halfway to the bound
        y=x+step;
        low=y<lb;  y(low)=(x(low)+lb(low))/2;
        high=y>ub; y(high)=(x(high)+ub(high))/2;
        fy=fobj(y);
        evals=evals+1;
        if fy<Best_score, Best_score=fy; Best_pos=y; end
        if mod(evals,SearchAgents_no)==0, Convergence_curve(evals/SearchAgents_no)=Best_score; end

        % Keep the new position if it is not worse
        way=way2+1;
        tries(way)=tries(way)+1;
        wins(way)=wins(way)+(fy<Fitness(i));
        if fy<Fitness(i)
            S_F(end+1)=F; S_CR(end+1)=CR; gain(end+1)=Fitness(i)-fy; steps(end+1,:)=y-x; %#ok<AGROW>
        end
        if fy<=Fitness(i), Positions(i,:)=y; Fitness(i)=fy; end
    end

    % The population size decreases linearly from N0 to N_min
    N_new=max(N_min,round_half_even(N0+(N_min-N0)*min(1,evals/Max_evals)));
    if N_new<N
        [~,idx]=sort(Fitness);
        idx=idx(1:N_new);
        Positions=Positions(idx,:); Fitness=Fitness(idx); N=N_new;
    end

    % The current of the next iteration: mean of the successful steps, weighted by their gains
    if isempty(gain), current=zeros(1,dim); else, current=(gain*steps)/sum(gain); end

    % Update the memories with the values that worked
    if ~isempty(S_F)
        w=gain/sum(gain);
        M_F(mem)=sum(w.*S_F.^2)/sum(w.*S_F);
        if sum(w.*S_CR)>0, M_CR(mem)=sum(w.*S_CR.^2)/sum(w.*S_CR); else, M_CR(mem)=0; end
        q=(wins+1)./(tries+2);
        M_p(mem)=q(2)/sum(q);
        mem=mod(mem,H)+1;
    end
end
end

% Orthonormal basis of the columns of V; columns that add no new direction are dropped
function U=basis(V)
[Q,R]=qr(V,0);
r=min(size(R));
d=abs(diag(R(:,1:r)));
U=Q(:,d>1e-12*max(1,max(abs(R(:)))));
end

% Round to the nearest integer; a tie goes to the even one, as round does in Python
function r=round_half_even(v)
r=round(v);
if abs(v-fix(v))==0.5, r=2*round(v/2); end
end
