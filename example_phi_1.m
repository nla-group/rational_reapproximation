% t-uniform approximation of f_t(z) = phi_1(-t*z).
% This generates Figure 3 from the paper
% "Rational reapproximation with real poles" 
% by Stefan Guettel and Shuai Shao, 2026.

clear all, close all
myaddpath
mydefaults

t = logspace(-3,0,31);                     % parameter set

N = 1e3; Z = logspace(0,6,N); Z = Z(:);    % approximation domain
F = @(t,x) (exp(-t.*x)-1)./(-t.*x);        % target functions
nmax = 40;                                 % maximum degree of shared approx
[Xm,Bm,Gm] = REIM(nmax,min(Z),max(Z),'exp');
% Xm: interpolation pts, Bm: (minus) poles, Gm: 1./(Xm+Bm). All computed by REIM

for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'tol',1e-8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end

%% Approximate with each degree n
for n = 1:nmax

s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);   % initial pole interval
[r2,~,~,~,~] = zt_scalar_2(n, Z, t,F,s0);     % r2 is the Zolotarev approximant


[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);    % apply reapproximation
% pols: shared poles, nf: nodal function

% obtain the reapproximant as a function handle r1
r1 = @(z, pol, res) ...
    ((1 - nf(z(:)) ./ nf(pol(:).')) ./ ...
    (z(:) - pol(:).')) * res(:);

gtest = 1./(Z(:)+Bm(1:n)');
r3 = gtest*(Gm(1:n,1:n)\F(t,Xm(1:n)));        % r3 is the REIM approximant

for k = 1:length(t)
    errRRvec(k) = norm(r1(Z,pole(:,k),resi(:,k)) - F(t(k),Z(:)),inf);
    errZolovec(k) = norm(r2(:,k)-F(t(k),Z(:)), inf);
    errREIMvec(k) = norm(r3(:,k)-F(t(k),Z(:)), inf);
end

% parameter-uniform error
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
ylabel('t-uniform error');
title('Approximation of $\phi_1(-tz)$ for $z \geq 0$ with $t \in [10^{-3}, 1]$', 'Interpreter','latex');

%mypdf('phi_1/phi1_TUE_3',0.6,2.0)