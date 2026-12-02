clear all, close all
mydefaults
myaddpath;


%mp.Digits(128) 

J = 70; h = 2/J; s = (-1+h:h:1-h)';    
[xx,yy] = meshgrid(s,s);               % 2D grid
x = xx(:); y = yy(:);                  
A = 0.2*gallery('poisson',J-1)/h^2;   % 2D Laplacian
b = (1-x.^2).*(1-y.^2).*exp(x);   % initial condition
b = b/norm(b); 

t = logspace(-4,0,31);     % time 
N = 1e3; Z = logspace(0,6,N); Z = Z(:); % discretization 
F = @(t,x) exp(-t.*x);             % functions to be fitted
M = speye(size(A,1));
nCF = 14; % degree of CF approximation
nZ = 40; % degree of Zolotarev approximation
nR = 40; % degree of rational reapproximation
%nRM =40;
mmax = 50;
%% new matrix and vector

%A = 0.1*(N+1)^2*gallery('tridiag',N);     % tridiagonal A
%rng('default')
%b = randn(N,1); 
%b = b/norm(b);            % normalized b
%M = speye(size(A,1));

%% Compute the CF near best approximants as the reference 
%load('cf_for_exp.mat', 'cfapprx')

[po, re] = modified_cf(nCF);  % poles (po) and residues (re) for approximating exp(-z)

for j = 1:length(t)  % poles and residues scaled for exp(-tz)
    pole(:,j) = (po/t(j))';
    resi(:,j) = (re/t(j))';
    for k = 1:nCF
        vCF(:,k) = (A-pole(k,j)*M)\b; 
    end
    cfapprx(:,j) = vCF*resi(:,j);   % obtain the CF approximants, this takes a long time to run
end

profile on

%% Compute the Zolotarev approximant
%{
for m = 1:mmax
tz=tic;
[pol, res, ~, ~,zer] = lspf_opt_inf_test(m, Z, t);  % Zolotarev poles (pol) and interpolation pts (zer)
times_zolo4(m)=toc(tz);
res = double(res);  % Zolotarev residues in double precision

for k = 1:length(pol)
   V(:,k) = (A-pol(k)*M)\b;
end

err_Zolo4(m) = max(vecnorm(V*res-cfapprx,2));  % Zolotarev approximation error

end
%}
%% Compute the rational reapproximant
for m = 1:mmax
s0 = log10([1*m/sqrt(2)/max(t) , 1*m/sqrt(2)/min(t)]);
tr = tic;
%[pol2, res2, ~, ~,~] = reapprox_core3(m,t,pole,resi);
[pol_r, interp_r, ~, ~] = reapprox_scalar_2(m,s0,pole);
Cmat = 1./(mp(Z)-mp(pol_r(:)'));
SubCmat = 1./(mp(interp_r(:))-mp(pol_r(:)'));
Subf = F(t,mp(interp_r(:)));
res_r_mp = SubCmat\Subf;
res_r = double(res_r_mp);

times_rr4(m)=toc(tr);
%res2 = double(res2);

for k = 1:length(pol_r)
   V2(:,k) = (A-pol_r(k)*M)\b;
end

err_RR(m) = max(vecnorm(V2*res_r-cfapprx,2));  % Zolotarev approximation error
%C = 1./(mp(Z)-mp(pol2));
err_bnd(m) = max(vecnorm(double(Cmat*res_r_mp-F(t,Z(:))),inf));

end
%}
%% Compute the REIM
%{
for m = 1:mmax
treim = tic;
[Xm,Bm,Gm] = REIM(m,min(Z),max(Z),'exp');
subexp = exp(-t.*Xm);
res3 = mp(Gm)\mp(subexp);
times_reim4(m)=toc(treim);

%res2 = double(res2);

for k = 1:length(Bm)
   V3(:,k) = (A+Bm(k)*M)\b;
end

err_Reim4(m) = max(vecnorm(V3*double(res3)-cfapprx,2));  % Zolotarev approximation error
%C = 1./(mp(Z)-mp(pol2));
%err_bnd = vecnorm(double(C*res2-f),inf);

end
%}


%profile off

%profile viewer


%
figure(1)
%semilogy(1:mmax, err_Reim4,'k-*');
%hold on
%semilogy(1:mmax, err_Zolo4,'b-*');
%hold on

semilogy(1:mmax, err_RR,'r-*');
hold on
semilogy(1:mmax,err_bnd,'k--','LineWidth',2);
hold off
title('Approximation of $\exp(-tA)b$','Interpreter','latex','FontSize',22);
xlabel('n','FontSize',22);
ylabel('2-norm error','FontSize',22);
set(gcf, 'color','w');
legend('2-norm error','bound','FontSize',19);
mypdf('matrix_example/exp_4_dec',0.6,1.5)
%}

%{
figure(2)
%semilogy(1:mmax, times_reim4,'k-*');
%hold on
%semilogy(1:mmax, times_zolo4,'b-*');
%hold on
semilogy(1:mmax, times_rr4,'r-*');
hold off
title('$T = [10^{-3}, 1]$','Interpreter','latex','FontSize',22);
xlabel('degree n','FontSize',22);
ylabel('Timing (s)','FontSize',22);
set(gcf, 'color','w');
legend('Zolotarev','reapprox','interpreter','latex','FontSize',19);
%mypdf('regularised_l2err/trid_time_for_4',0.6,1.5)
%}


%{
figure(3)
semilogy(1:mmax,err_RR1,'LineWidth',2);
hold on
semilogy(1:mmax,err_RR2,'LineWidth',2);
hold on
semilogy(1:mmax,err_RR3,'LineWidth',2);
hold on
semilogy(1:mmax,err_RR3,'LineWidth',2);
hold off
title('approximation of $\mathbf{u}(t)=\exp(-t\mathbf{A})\mathbf{b}$','Interpreter','latex','FontSize',17);
xlabel('degree n','FontSize',17);
ylabel('2-norm error','FontSize',17);
set(gcf, 'color','w');
legend('$\beta = 1$','$\beta = 2$','$\beta = 3$','$\beta = 4$','interpreter','latex','FontSize',15);
%mypdf('regularised_l2err/err1234',0.6,1.5);
%}
%% Compute the rEIM approximant
%{
[Xm,Bm,Gm] = REIM(nRM,min(Z),max(Z),'exp');
subexp = exp(-t.*Xm);
res3 = mp(Gm)\mp(subexp);
res3 = double(res3);

for k = 1:length(Bm)
   V3(:,k) = (A-Bm(k)*M)\b;
end

err_RM = vecnorm(V3*res3-cfapprx,2);  % Zolotarev approximation error
%}

%% Plot the normalized M-norm error for both
%{
figure(1)
%loglog(t, err_RM,'k-*','LineWidth',2);
%hold on
%loglog(t, err_Zolo,'b-*','LineWidth',2);
%hold on
loglog(t, err_RR,'r-*','LineWidth',2);
%hold on
%loglog(t, err_bnd,'--x','Color',[.4,.4,.4],'LineWidth',2)
%hold off
%title('approximation of $\bm{u}(t) = \exp(-t\bm{A})\bm{b}$','Interpreter','latex','FontSize',16);
title('approximation of $\mathbf{u}(t)=\exp(-t\mathbf{A})\mathbf{b}$','Interpreter','latex','FontSize',22);
%legend('rEIM','Zolotarev','reapprox','Location','northeast','FontSize',16);
%legend('reapprox','bound','Location','northeast','FontSize',20);
xlabel('time t','FontSize',22,'Interpreter','latex');
ylabel('2-norm error','FontSize',22,'Interpreter','latex');
%ylim([1e-4 1e0])
set(gcf, 'color','w');
%ylim([1e-4 1e0])
%yticks([1e-4 1e-3 1e-2 1e-1 1e0])
%mypdf('paper_exp/2_40a',0.6,1.5);
%}
