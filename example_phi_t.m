% t-uniform approximation of f_t(z) = phi_t(-z).
% This generates Figure 4 from the paper
% "Rational reapproximation with real poles" 
% by Stefan Guettel and Shuai Shao, 2026.

clear all, close all
myaddpath
mydefaults

t = 0:3;                     % parameter set
ncf = 16;                    % degree of CF approximation
N = 1e3; Z = logspace(0,6,N); Z = Z(:);    % approximation domain
F = @(t,z) phi(t,z);         % target functions

function val = phi(t,z)
    z = z(:);
    t = t(:).';

    val = zeros(numel(z), numel(t));

    for ii = 1:numel(t)
        k = t(ii);

        if k == 0
            val(:,ii) = exp(-z);
        else
            j = 0:k-1;
            val(:,ii) = ...
                (exp(-z) - sum((-z).^j ./ factorial(j), 2)) ...
                ./ (-z).^k;
        end
    end
end

nmax = 40;                                 % maximum degree of shared approximation
[Xm,Bm,Gm] = REIM(nmax,min(Z),max(Z),'exp');
% Xm: interpolation pts, Bm: (minus) poles, Gm: 1./(Xm+Bm). All computed by REIM
  
% poles and residues for phi_t(-z) with t = 0
[pol, res] = modified_cf(ncf);
pole = pol(:);
resi(:,1) = res(:);

for j = 2:length(t)  % residues for phi_t(-z) with t = 1,2,3, poles are the same as for t = 0
    resi(:,j)=(-resi(:,j-1))./pole;
end

%% Approximate with each degree n
for n = 1:nmax

s0 = log10([0.9*n/sqrt(2) , 1.1*n/sqrt(2)]);   % initial pole interval
[r2,~,~,~,~] = zt_scalar_2(n, Z, t,F,s0);     % r2 is the Zolotarev approximant

[pols, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);         % apply reapproximation
% pols: shared poles, nf: nodal function

% obtain the reapproximant as a function handle r1
r1 = @(z, pol, res) ...
    ((1 - nf(z(:)) ./ nf(pol(:).')) ./ ...
    (z(:) - pol(:).')) * res(:);

gtest = 1./(Z(:)+Bm(1:n)');
r3 = gtest*(Gm(1:n,1:n)\F(t,Xm(1:n)));        % r3 is the REIM approximant

for k = 1:length(t)
    errRRvec(k) = norm(r1(Z,pole,resi(:,k)) - F(t(k),Z(:)),inf);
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
title('Approximation of $\phi_t(-z)$ for $z \geq 0$ with $t = 0,1,2,3$', 'Interpreter','latex');
%mypdf('phi_i/phiset_TUE_3',0.6,2.0)