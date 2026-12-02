clear all, close all

myaddpath;
mydefaults

t = logspace(-3,0,31);                  % parameter set

N = 1e3; Z = logspace(0,6,N); Z = Z(:); % approximation domain

F = @(t,x) exp(-t.*x);                  % target functions

nmax = 50;                              % maximum degree of shared approx

%{
[po, re] = modified_cf(nCF);  % CF poles (po) and residues (re) for approximating exp(-z)

for j = 1:length(t)  % CF poles and residues scaled for exp(-tz)
    pole(:,j) = (po/t(j))';
    resi(:,j) = (re/t(j))';
end
%}

for j = 1:length(t)  % AAA poles and residues scaled for exp(-tz)
    [~, pol, res] = aaa(F(t(j),Z),Z,'degree',8);  
    pole(:,j) = pol(:);
    resi(:,j) = res(:);
end
%% Approximate with each degree n
for n = 1:nmax

s0 = log10([1*n/sqrt(2)/max(t) , 1*n/sqrt(2)/min(t)]);  % initial pole interval
[~, ~, ~, nf] = reapprox_scalar_2(n,s0,pole);        % apply reapproximation
     
min_s_pol(n)=min(abs(nf(pole)),[],'all');
root_min(n) = (min_s_pol(n)).^(1/n);

end

%% Plot
figure(1)
semilogy(1:n,min_s_pol,'LineWidth',2);

figure(2)
plot(1:n,root_min,'LineWidth',2)