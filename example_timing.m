% t-uniform approximation with real poles.
% This generates Table 4.1 from the paper
% "Rational reapproximation with poles" 
% by Stefan Guettel and Shuai Shao, 2026.

% IMPORTANT:
% Below should be the path to the Advanpix MP Toolbox (https://www.advanpix.com/)
% Note that this toolbox is being removed from the path for the timings
% when it is not needed. This is because otherwise timings may be
% negatively affected.

mp_path = 'D:\Matlab\Multiprecision Computing Toolbox';
mp_path = 'C:\The University of Manchester Dropbox\Stefan Guettel\Matlab\Multiprecision Computing Toolbox';

N = 1e3; Z = logspace(0,6,N); Z = Z(:); % approximation domain

%% Resolvent functions
t = linspace(10,1000,50); t=t*1i;         % parameter set
F = @(t,x) 1./(x-t);

n = 20;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_resolv_20 = toc(tRM);
disp(['resolv: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_resolv_20), ' seconds'])

%%
tRR = tic;
s0 = log10([0.9*sqrt(min(abs(t))*max(abs(t))),1.1*sqrt(min(abs(t))*max(abs(t)))]); % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,t);
times_RR_resolv_20 = toc(tRR);
disp(['resolv: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_resolv_20), ' seconds'])

%%
addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_resolv_20 = toc(tZ);
disp(['resolv: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_resolv_20), ' seconds'])
rmpath(mp_path);

%%
n = 40;
tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_resolv_40 = toc(tRM);
disp(['resolv: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_resolv_40), ' seconds'])

tRR = tic;
s0 = log10([0.9*sqrt(min(abs(t))*max(abs(t))),1.1*sqrt(min(abs(t))*max(abs(t)))]); % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,t);
times_RR_resolv_40 = toc(tRR);
disp(['resolv: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_resolv_40), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_resolv_40 = toc(tZ);
disp(['resolv: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_resolv_40), ' seconds'])
rmpath(mp_path);


%% Exponential functions
t = logspace(-3,0,31);                  % parameter set

F = @(t,x) exp(-t.*x);  
n = 20;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_exp_20 = toc(tRM);
disp(['exp: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_exp_20), ' seconds'])

tRR = tic;
for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'degree',8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end
s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_exp_20 = toc(tRR);
disp(['exp: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_exp_20), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_exp_20 = toc(tZ);
disp(['exp: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_exp_20), ' seconds'])
rmpath(mp_path);

n = 40;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_exp_40 = toc(tRM);
disp(['exp: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_exp_40), ' seconds'])

tRR = tic;
for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'degree',8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end
s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_exp_40 = toc(tRR);
disp(['exp: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_exp_40), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_exp_40 = toc(tZ);
disp(['exp: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_exp_40), ' seconds'])
rmpath(mp_path);




%% Phi_1 functions
F = @(t,x) (exp(-t.*x)-1)./(-t.*x); 
n = 20;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_phi1_20 = toc(tRM);
disp(['phi_1: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_phi1_20), ' seconds'])

tRR = tic;
for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'degree',8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end
s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_phi1_20 = toc(tRR);
disp(['phi_1: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_phi1_20), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_phi1_20 = toc(tZ);
disp(['phi_1: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_phi1_20), ' seconds'])
rmpath(mp_path);

n = 40;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_phi1_40 = toc(tRM);
disp(['phi_1: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_phi1_40), ' seconds'])

tRR = tic;
for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'degree',8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end
s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_phi1_40 = toc(tRR);
disp(['phi_1: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_phi1_40), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_phi1_40 = toc(tZ);
disp(['phi_1: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_phi1_40), ' seconds'])
rmpath(mp_path);

%% Phi_t functions
t = 0:3;                     % parameter set
ncf = 16;
F = @(t,z) phi(t,z);
n = 20;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_phit_20 = toc(tRM);
disp(['phi_t: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_phit_20), ' seconds'])

tRR = tic;
[pol, res] = modified_cf(ncf);
pole = pol(:);
resid(:,1) = res(:);
for j = 2:length(t)  % AAA poles and residues scaled for exp(-tz)
    resid(:,j)=(-resid(:,j-1))./pole;
end
s0 = log10([0.9*n/sqrt(2) , 1.1*n/sqrt(2)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_phit_20 = toc(tRR);
disp(['phi_t: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_phit_20), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_phit_20 = toc(tZ);
disp(['phi_t: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_phit_20), ' seconds'])
rmpath(mp_path);

n = 40;

tRM = tic;
[~,Bm,~] = REIM(n,min(Z),max(Z),'exp');
times_RM_phit_40 = toc(tRM);
disp(['phi_t: Timing for REIM with n = ', num2str(n), ' is: ', num2str(times_RM_phit_40), ' seconds'])

tRR = tic;
[pol, res] = modified_cf(ncf);
pole = pol(:);
resid(:,1) = res(:);
for j = 2:length(t)  % AAA poles and residues scaled for exp(-tz)
    resid(:,j)=(-resid(:,j-1))./pole;
end
s0 = log10([0.9*n/sqrt(2) , 1.1*n/sqrt(2)]);  % initial pole interval
[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);  
times_RR_phit_40 = toc(tRR);
disp(['phi_t: Timing for RR with n = ', num2str(n), ' is: ', num2str(times_RR_phit_40), ' seconds'])

addpath(mp_path);
tZ = tic;
[~,polz,~,~,~] = zt_scalar_2(n, Z, t,F,s0);
times_Z_phit_40 = toc(tZ);
disp(['phi_t: Timing for ZT with n = ', num2str(n), ' is: ', num2str(times_Z_phit_40), ' seconds'])
rmpath(mp_path);




