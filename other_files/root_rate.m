clear all, close all
mydefaults
myaddpath
%% This file aims at testing if |s_n(z)|^(1/n) converges to some constant as n becomes large

N = 1e3; Z = logspace(0,6,N);   % approx domain
n = 30;                         % degree of shared approx
F = @(t,z) exp(-t.*z);          % target function

t = logspace(-3,0,31);          % parameter set

nCF = 14;                       % degree of CF approx

s0 = log10([n/sqrt(2)/max(t) , n/sqrt(2)/min(t)]); % initial pole interval

[po, re] = modified_cf(nCF);  % poles (po) and residues (re) for approximating exp(-z)
for j = 1:length(t)  % poles and residues scaled for exp(-tz)
    pole(:,j) = (po/t(j))';
    resi(:,j) = (re/t(j))';
end
[~, ~, ss, ~] = reapprox_scalar_2(n,s0,pole);   % apply reapprox, ss: refined interval


%% fix the condenser and increase the degree
for m = 1:40
[intp,~,~,pols] = dkz09_mapped2(m, -10^ss(2), -10^ss(1)); 
    intp = intp(:); 
    pols = pols(:);
    
    % nodal function as a function handle
    r = @(x) 1;
    for j = 1:m
        r = @(x) r(x) .* (x - intp(j))./(x - pols(j));
    end

% pick a CF pole for each t, and compute the associated root rate
for k = 1:length(t)
rootrate(m,k) = (abs(r(pole(1,k)))).^(1/m);
end

end
%% Plot
plot(rootrate)
set(gcf,'Color','w')
xlabel('n','Interpreter','latex');
ylabel('$|s_n(z)|^{1/n}$','Interpreter','latex')
ylim([1 10])
