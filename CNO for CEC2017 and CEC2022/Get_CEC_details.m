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

% [lb,ub,fobj,f_opt,max_FEs]=Get_CEC_details(Suite,F,dim) gives function F of the CEC 2017 or CEC 2022 test suite
% with dim variables: the bounds, the function, its optimum value and the number of evaluations the suite allows.
%   'CEC2017': F = 1 and 3 to 30 (F2 was removed from the suite), dim = 10, 30, 50 or 100; 10,000*dim evaluations
%   'CEC2022': F = 1 to 12, dim = 10 or 20; 200,000 (dim = 10) or 1,000,000 (dim = 20) evaluations
% The functions are a MATLAB version of the organisers' C code (cec17_test_func.cpp, cec22_test_func.cpp) and give
% the same values; no compiler is needed. The first call downloads the organisers' data files (shift vectors,
% rotation matrices and permutations) into the folder cec2017_data or cec2022_data next to this file.
% N. H. Awad et al., CEC 2017 technical report, 2016; A. Kumar et al., CEC 2022 technical report, 2021.

function [lb,ub,fobj,f_opt,max_FEs]=Get_CEC_details(Suite,F,dim)

Suite=upper(Suite);
switch Suite
    case 'CEC2017'
        if ~ismember(F,[1 3:30]), error('CEC2017 has the functions 1 and 3 to 30 (F2 was removed from the suite).'); end
        if ~ismember(dim,[10 30 50 100]), error('CEC2017 is defined for dim = 10, 30, 50 and 100.'); end
        f_opt=100*F;
        max_FEs=10000*dim;
    case 'CEC2022'
        if ~ismember(F,1:12), error('CEC2022 has the functions 1 to 12.'); end
        if ~ismember(dim,[10 20]), error('CEC2022 is defined for dim = 10 and 20.'); end
        optima=[300 400 600 800 900 1800 2000 2200 2300 2400 2600 2700];
        f_opt=optima(F);
        if dim==10, max_FEs=200000; else, max_FEs=1000000; end
    otherwise
        error('Suite must be ''CEC2017'' or ''CEC2022''.');
end
lb=-100;
ub=100;
p=load_data(Suite,F,dim);
if strcmp(Suite,'CEC2017')
    fobj=@(x) cec2017(x(:),F,p)+f_opt;
else
    fobj=@(x) cec2022(x(:),F,p)+f_opt;
end
end

%% The two suites

function f=cec2017(x,F,p)
o=p.o; M=p.M; S=p.S;
switch F
    case 1,  f=sr_fun('bent_cigar',x,o,M);
    case 3,  f=sr_fun('zakharov',x,o,M);
    case 4,  f=sr_fun('rosenbrock',x,o,M);
    case 5,  f=sr_fun('rastrigin',x,o,M);
    case 6,  f=schaffer_f7(x-o);                   % as in the C code, without the rotation
    case 7,  f=bi_rastrigin(x-o,o,M);
    case 8,  f=sr_fun('rastrigin',x,o,M);          % as in the C code, without the steps of the non-continuous version
    case 9,  f=levy(M*(x-o),1);                    % as in the C code, the optimum is where M*(x-o) = 1
    case 10, f=sr_fun('schwefel',x,o,M);
    case {11,12,13,14,15,16,17,18,19,20}
        f=hybrid2017(F,x,o,M,S);
    case 21, f=composition(x,o,M,[10 20 30],[0 100 200],{'rosenbrock',1,1; 'ellips',1e4,1e10; 'rastrigin',1,1});
    case 22, f=composition(x,o,M,[10 20 30],[0 100 200],{'rastrigin',1,1; 'griewank',1000,100; 'schwefel',1,1});
    case 23, f=composition(x,o,M,[10 20 30 40],[0 100 200 300], ...
                 {'rosenbrock',1,1; 'ackley',1000,100; 'schwefel',1,1; 'rastrigin',1,1});
    case 24, f=composition(x,o,M,[10 20 30 40],[0 100 200 300], ...
                 {'ackley',1000,100; 'ellips',1e4,1e10; 'griewank',1000,100; 'rastrigin',1,1});
    case 25, f=composition(x,o,M,[10 20 30 40 50],[0 100 200 300 400], ...
                 {'rastrigin',1e4,1e3; 'happycat',1000,1e3; 'ackley',1000,100; 'discus',1e4,1e10; 'rosenbrock',1,1});
    case 26, f=composition(x,o,M,[10 20 20 30 40],[0 100 200 300 400], ...
                 {'escaffer6',1e4,2e7; 'schwefel',1,1; 'griewank',1000,100; 'rosenbrock',1,1; 'rastrigin',1e4,1e3});
    case 27, f=composition(x,o,M,[10 20 30 40 50 60],[0 100 200 300 400 500], ...
                 {'hgbat',1e4,1000; 'rastrigin',1e4,1e3; 'schwefel',1e4,4e3; 'bent_cigar',1e4,1e30; ...
                  'ellips',1e4,1e10; 'escaffer6',1e4,2e7});
    case 28, f=composition(x,o,M,[10 20 30 40 50 60],[0 100 200 300 400 500], ...
                 {'ackley',1000,100; 'griewank',1000,100; 'discus',1e4,1e10; 'rosenbrock',1,1; ...
                  'happycat',1000,1e3; 'escaffer6',1e4,2e7});
    case {29,30}                                   % three hybrid functions, each with its own shift and rotation
        if F==29, parts=[15 16 17]; else, parts=[15 18 19]; end
        fit=zeros(3,1);
        for i=1:3
            fit(i)=hybrid2017(parts(i),x,o(:,i),M(:,:,i),S(:,i));
        end
        f=cf_cal(x,o,[10 30 50],[0 100 200],fit);
end
end

function f=hybrid2017(F,x,o,M,S)
switch F
    case 11, f=hybrid(x,o,M,S,[0.2 0.4 0.4],{'zakharov','rosenbrock','rastrigin'});
    case 12, f=hybrid(x,o,M,S,[0.3 0.3 0.4],{'ellips','schwefel','bent_cigar'});
    case 13, f=hybrid(x,o,M,S,[0.3 0.3 0.4],{'bent_cigar','rosenbrock','bi_rastrigin'});
    case 14, f=hybrid(x,o,M,S,[0.2 0.2 0.2 0.4],{'ellips','ackley','schaffer_f7','rastrigin'});
    case 15, f=hybrid(x,o,M,S,[0.2 0.2 0.3 0.3],{'bent_cigar','hgbat','rastrigin','rosenbrock'});
    case 16, f=hybrid(x,o,M,S,[0.2 0.2 0.3 0.3],{'escaffer6','hgbat','rosenbrock','schwefel'});
    case 17, f=hybrid(x,o,M,S,[0.1 0.2 0.2 0.2 0.3],{'katsuura','ackley','grie_rosen','schwefel','rastrigin'});
    case 18, f=hybrid(x,o,M,S,[0.2 0.2 0.2 0.2 0.2],{'ellips','ackley','rastrigin','hgbat','discus'});
    case 19, f=hybrid(x,o,M,S,[0.2 0.2 0.2 0.2 0.2],{'bent_cigar','rastrigin','grie_rosen','weierstrass','escaffer6'});
    case 20, f=hybrid(x,o,M,S,[0.1 0.1 0.2 0.2 0.2 0.2],{'hgbat','katsuura','ackley','rastrigin','schwefel','schaffer_f7'});
end
end

function f=cec2022(x,F,p)
o=p.o; M=p.M; S=p.S;
switch F
    case 1,  f=sr_fun('zakharov',x,o,M);
    case 2,  f=sr_fun('rosenbrock',x,o,M);
    case 3,  f=schaffer_f7(x-o);                   % as in the C code, without the rotation
    case 4,  f=sr_fun('rastrigin',x,o,M);          % as in the C code, without the steps of the non-continuous version
    case 5,  f=levy(M*(x-o),0);
    case 6,  f=hybrid(x,o,M,S,[0.4 0.4 0.2],{'bent_cigar','hgbat','rastrigin'});
    case 7,  f=hybrid(x,o,M,S,[0.1 0.2 0.2 0.2 0.1 0.2],{'hgbat','katsuura','ackley','rastrigin','schwefel','schaffer_f7'});
    case 8,  f=hybrid(x,o,M,S,[0.3 0.2 0.2 0.1 0.2],{'katsuura','happycat','grie_rosen','schwefel','ackley'});
    case 9,  f=composition(x,o,M,[10 20 30 40 50],[0 200 300 100 400], ...
                 {'rosenbrock',1e4,1e4; 'ellips',1e4,1e10; 'bent_cigar',1e4,1e30; 'discus',1e4,1e10; 'ellips',1e4,1e10}, ...
                 [1 1 1 1 0]);                     % the last part is not rotated
    case 10, f=composition(x,o,M,[20 10 10],[0 200 100],{'schwefel',1,1; 'rastrigin',1,1; 'hgbat',1,1},[0 1 1]);
    case 11, f=composition(x,o,M,[20 20 30 30 20],[0 200 300 400 200], ...
                 {'escaffer6',1e4,2e7; 'schwefel',1,1; 'griewank',1000,100; 'rosenbrock',1,1; 'rastrigin',1e4,1e3});
    case 12, f=composition(x,o,M,[10 20 30 40 50 60],[0 300 500 100 400 200], ...
                 {'hgbat',1e4,1000; 'rastrigin',1e4,1e3; 'schwefel',1e4,4e3; 'bent_cigar',1e4,1e30; ...
                  'ellips',1e4,1e10; 'escaffer6',1e4,2e7});
end
end

%% Shifted and rotated, hybrid and composition functions

function f=sr_fun(name,x,o,M)
% basic function at the shifted, scaled and rotated point
f=fun(name,M*((x-o)*rate(name)));
end

function f=hybrid(x,o,M,S,Gp,parts)
% the shifted and rotated point is permuted and cut into parts, one per basic function
n=numel(x);
y=M*(x-o);
y=y(S);
G=ceil(Gp(1:end-1)*n);
G(end+1)=n-sum(G);
f=0;
i0=0;
for k=1:numel(parts)
    part=y(i0+1:i0+G(k));
    switch parts{k}
        case 'schaffer_f7', f=f+schaffer_f7(y(1:G(k)));   % as in the C code, which reads the first values of y here
        case 'bi_rastrigin', f=f+bi_rastrigin(part,o,[]);
        otherwise, f=f+fun(parts{k},part*rate(parts{k}));
    end
    i0=i0+G(k);
end
end

function f=composition(x,o,M,delta,bias,parts,rotated)
% weighted mean of basic functions, each with its own shift and rotation; part i has the value c1*f/c2
k=size(parts,1);
if nargin<7, rotated=ones(1,k); end
fit=zeros(k,1);
for i=1:k
    z=(x-o(:,i))*rate(parts{i,1});
    if rotated(i), z=M(:,:,i)*z; end
    fit(i)=parts{i,2}*fun(parts{i,1},z)/parts{i,3};
end
f=cf_cal(x,o,delta,bias,fit);
end

function f=cf_cal(x,o,delta,bias,fit)
n=numel(x);
k=numel(fit);
w=zeros(k,1);
for i=1:k
    d2=sum((x-o(:,i)).^2);
    if d2~=0
        w(i)=(1/d2)^0.5*exp(-d2/2/n/delta(i)^2);
    else
        w(i)=1e99;
    end
end
if max(w)==0, w(:)=1; end
f=sum(w/sum(w).*(fit+bias(:)));
end

%% Basic functions of the C code; z is the shifted, scaled and rotated point (a column)

function r=rate(name)
% factor by which the C code scales the shifted point before the rotation
switch name
    case 'rosenbrock', r=2.048/100;
    case 'rastrigin', r=5.12/100;
    case 'schwefel', r=1000/100;
    case 'weierstrass', r=0.5/100;
    case 'griewank', r=600/100;
    case {'katsuura','grie_rosen','happycat','hgbat'}, r=5/100;
    otherwise, r=1;
end
end

function f=fun(name,z)
n=numel(z);
switch name
    case 'bent_cigar'
        f=z(1)*z(1)+sum(1e6*z(2:n).*z(2:n));
    case 'discus'
        f=1e6*z(1)*z(1)+sum(z(2:n).*z(2:n));
    case 'ellips'
        f=sum(10.^(6*(0:n-1)'/(n-1)).*z.*z);
    case 'zakharov'
        s=sum(0.5*(1:n)'.*z);
        f=sum(z.*z)+s^2+s^4;
    case 'rosenbrock'
        z=z+1;
        t1=z(1:n-1).*z(1:n-1)-z(2:n);
        t2=z(1:n-1)-1;
        f=sum(100*t1.*t1+t2.*t2);
    case 'rastrigin'
        f=sum(z.*z-10*cos(2*pi*z)+10);
    case 'griewank'
        f=1+sum(z.*z)/4000-prod(cos(z./sqrt((1:n)')));
    case 'ackley'
        f=2.718281828459045-20*exp(-0.2*sqrt(sum(z.*z)/n))-exp(sum(cos(2*pi*z))/n)+20;
    case 'weierstrass'
        k=0:20;
        a=0.5.^k;
        c=2*pi*3.^k;
        f=sum(sum(a.*cos(c.*(z+0.5))))-n*sum(a.*cos(c*0.5));
    case 'schwefel'
        z=z+4.209687462275036e+002;
        f=0;
        for i=1:n
            if z(i)>500
                r=rem(z(i),500);
                f=f-(500-r)*sin(sqrt(500-r))+((z(i)-500)/100)^2/n;
            elseif z(i)<-500
                r=rem(abs(z(i)),500);
                f=f-(-500+r)*sin(sqrt(500-r))+((z(i)+500)/100)^2/n;
            else
                f=f-z(i)*sin(sqrt(abs(z(i))));
            end
        end
        f=f+4.189828872724338e+002*n;
    case 'katsuura'
        t=2.^(1:32);
        zt=z.*t;
        temp=sum(abs(zt-floor(zt+0.5))./t,2);
        f=prod((1+(1:n)'.*temp).^(10/n^1.2));
        f=f*(10/n/n)-10/n/n;
    case 'grie_rosen'
        z=z+1;
        zn=z([2:n 1]);                             % pairs (z1,z2), ..., (zn,z1)
        t1=z.*z-zn;
        t2=z-1;
        t=100*t1.*t1+t2.*t2;
        f=sum(t.*t/4000-cos(t)+1);
    case 'escaffer6'
        zn=z([2:n 1]);
        s=z.*z+zn.*zn;
        t1=sin(sqrt(s)).^2;
        t2=1+0.001*s;
        f=sum(0.5+(t1-0.5)./(t2.*t2));
    case 'happycat'
        z=z-1;
        r2=sum(z.*z);
        s=sum(z);
        f=abs(r2-n)^0.25+(0.5*r2+s)/n+0.5;
    case 'hgbat'
        z=z-1;
        r2=sum(z.*z);
        s=sum(z);
        f=abs(r2^2-s^2)^0.5+(0.5*r2+s)/n+0.5;
end
end

function f=schaffer_f7(y)
% as in the C code, y is the shifted point before the rotation (in F14 and F20 of CEC 2017 and F7 of CEC 2022: the
% first values of the permuted point)
n=numel(y);
s=sqrt(y(1:n-1).^2+y(2:n).^2);
t=sin(50*s.^0.2);
f=sum(sqrt(s)+sqrt(s).*t.*t);
f=f*f/(n-1)/(n-1);
end

function f=bi_rastrigin(y,o,M)
% Lunacek bi-Rastrigin function as in the C code: y is the shifted point (F7 of CEC 2017) or a part of the permuted
% point (F13, M = []: no rotation); the signs of the shift vector o flip the coordinates
n=numel(y);
mu0=2.5;
d=1;
s=1-1/(2*sqrt(n+20)-8.2);
mu1=-sqrt((mu0*mu0-d)/s);
z=2*(y*(10/100));
neg=o(1:n)<0;
z(neg)=-z(neg);
t=z+mu0;
tmp1=sum((t-mu0).^2);
tmp2=sum((t-mu1).^2)*s+d*n;
if ~isempty(M), z=M*z; end
f=min(tmp1,tmp2)+10*(n-sum(cos(2*pi*z)));
end

function f=levy(z,c)
% Levy function; CEC 2017 uses c = 1 (as in its C code), CEC 2022 c = 0
w=1+(z-c)/4;
f=sin(pi*w(1))^2+sum((w(1:end-1)-1).^2.*(1+10*sin(pi*w(1:end-1)+1).^2))+(w(end)-1)^2*(1+sin(2*pi*w(end))^2);
end

%% Data files

function p=load_data(Suite,F,D)
folder=data_folder(Suite);
if strcmp(Suite,'CEC2017')
    composition=F>=21; hybrid=F>=11 && F<=20;
else
    composition=F>=9; hybrid=F>=6 && F<=8;
end
v=read_numbers(fullfile(folder,sprintf('M_%d_D%d.txt',F,D)));
K=floor(numel(v)/(D*D));
p.M=permute(reshape(v(1:K*D*D),D,D,K),[2 1 3]);  % the file holds the matrices row by row
file=fullfile(folder,sprintf('shift_data_%d.txt',F));
if composition                                   % one shift vector per line
    lines=splitlines(strtrim(fileread(file)));
    lines=lines(~cellfun(@isempty,strtrim(lines)));
    p.o=zeros(D,numel(lines));
    for i=1:numel(lines)
        v=sscanf(lines{i},'%f');
        p.o(:,i)=v(1:D);
    end
else
    v=read_numbers(file);
    p.o=v(1:D);
end
p.S=[];
if hybrid
    v=read_numbers(fullfile(folder,sprintf('shuffle_data_%d_D%d.txt',F,D)));
    p.S=v(1:D);
elseif strcmp(Suite,'CEC2017') && F>=29
    v=read_numbers(fullfile(folder,sprintf('shuffle_data_%d_D%d.txt',F,D)));
    p.S=reshape(v(1:10*D),D,10);
end
end

function v=read_numbers(file)
fid=fopen(file,'r');
if fid<0, error('Cannot open %s.',file); end
v=fscanf(fid,'%f');
fclose(fid);
end

function folder=data_folder(Suite)
% the organisers' data files: downloaded from their GitHub repository the first time, then read from this folder
folder=fullfile(fileparts(mfilename('fullpath')),[lower(Suite) '_data']);
if exist(folder,'dir'), return, end
if strcmp(Suite,'CEC2017')
    url=['https://raw.githubusercontent.com/P-N-Suganthan/CEC2017-BoundContrained/' ...
         '2c54cad22f015e803edb09ea86d4c961f5bab644/CEC17_fast_pow-C%2B%2B.zip'];
    inside=fullfile('CEC17_fast_pow','input_data');
else
    url=['https://raw.githubusercontent.com/P-N-Suganthan/2022-SO-BO/' ...
         'de20505283b76ec6bf17a2e8fc6052e655830691/CEC2022.zip'];
    inside=fullfile('CEC2022','C-Code','input_data');
end
fprintf('Downloading the %s data files from the organisers'' GitHub repository\n',Suite);
tmp=tempname;
try
    zipfile=websave([tmp '.zip'],url,weboptions('Timeout',120));
    unzip(zipfile,tmp);
    movefile(fullfile(tmp,inside),folder);
catch err
    if exist([tmp '.zip'],'file'), delete([tmp '.zip']); end
    if exist(tmp,'dir'), rmdir(tmp,'s'); end
    error('Could not download %s (%s). Download it by hand, unzip it and copy its folder input_data to %s.', ...
          url,err.message,folder);
end
delete([tmp '.zip']);
rmdir(tmp,'s');
end
