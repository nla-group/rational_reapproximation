clear all, close all

myaddpath;
mydefaults

t = linspace(10,500,50); t=-t;             % parameter set

N = 1e3; Z = logspace(0,6,N); Z = Z(:);    % approximation domain
F = @(t,x) 1./(x-t);                       % target functions
nmax = 30;                                 % maximum degree of shared approx
[Xm,Bm,Gm] = REIM(nmax,min(Z),max(Z),'exp');
% Xm: interpolation pts, Bm: (minus) poles, Gm: 1./(Xm+Bm). All computed by REIM

%% the case when degree n = 1
n = 1;
s0 = log10([n/sqrt(2)/max(abs(t)) , n/sqrt(2)/min(abs(t))]); % initial pole interval

[pols, ~, s_r, nf] = reapprox_scalar_2(n,s0,t);  % apply reapproximation
% pols: shared poles, s_r: refined pole interval, nf: nodal function

% obtain the reapproximant as a function handle r1
r1 = @(z, pol, res) ...
    ((1 - nf(z(:)) ./ nf(pol(:).')) ./ ...
    (z(:) - pol(:).')) * res(:);


[r2,~,~,s_z,~] = zt_scalar_2(n, Z, t,F,s0);   % r2 is the Zolotarev approximant

gtest = 1./(Z(:)+Bm(1:n)');
r3 = gtest*(Gm(1:n,1:n)\F(t,Xm(1:n)));        % r3 is the REIM approximant

for k = 1:length(t)
    errRRvec(k) = norm(r1(Z,t(k),1) - F(t(k),Z(:)),inf);
    errZolovec(k) = norm(r2(:,k)-F(t(k),Z(:)), inf);
    errREIMvec(k) = norm(r3(:,k)-F(t(k),Z(:)), inf);
end

% parameter-uniform error 
maxRRerr(n)=max(errRRvec);
maxZoloerr(n)=max(errZolovec);
maxREIMerr(n)=max(errREIMvec);


%% Repeat for n > 1
for n = 2:nmax

[pols, ~, s_r, nf] = reapprox_scalar_2(n,s_r,t);   
% use the pole interval computed for degree n as the initial pole interval
% for degree n+1

r1 = @(z, pol, res) ...
    ((1 - nf(z(:)) ./ nf(pol(:).')) ./ ...
    (z(:) - pol(:).')) * res(:);


[r2,~,~,s_z,~] = zt_scalar_2(n, Z, t,F,s_z);

gtest = 1./(Z(:)+Bm(1:n)');
r3 = gtest*(Gm(1:n,1:n)\F(t,Xm(1:n)));

for k = 1:length(t)
    errRRvec(k) = norm(r1(Z,t(k),1) - F(t(k),Z(:)),inf);
    errZolovec(k) = norm(r2(:,k)-F(t(k),Z(:)), inf);
    errREIMvec(k) = norm(r3(:,k)-F(t(k),Z(:)), inf);
end

maxRRerr(n)=max(errRRvec);
maxZoloerr(n)=max(errZolovec);
maxREIMerr(n)=max(errREIMvec);

end


%% Plot
semilogy(1:nmax,maxREIMerr,'k-*')
hold on
semilogy(1:nmax,maxZoloerr,'b-*')
semilogy(1:nmax,maxRRerr,'r-*')

hold off

legend('rEIM','ZT','RR');
set(gcf,'Color','w');
xlabel('n');
ylabel('parameter-uniform error');
title('Approximation of $\frac{1}{z+t}$ for $z \geq 0$ with $t \in [10, 500]$', 'Interpreter','latex');
%mypdf('resolv/resolv_TUE',0.6,2.0)