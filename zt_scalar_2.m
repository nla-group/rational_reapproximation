function [r, pols, res, s, interp] = zt_scalar_2(m, x, t,f,s0)
% Input: degree of shared-pole approximants (m), domain (x), time (t),
% target function (f) with variables t and x, initial guess of pole
% interval (s0)

% Output: approximants (r) evaluated on x at t, poles of r (pols), residues of r (res), 
% a refined pole interval (s), interpolation nodes of r (interp) for the 
% time-uniform partial fraction approximation of exp(-tx) on a possibly 
% unbounded positive interval x. Here, t should be a positive bounded time interval.

% The poles are obtained by solving a Zolotarev approximation problem on
% the condenser [-inf,0] U [c,d]. As the interval [c,d] is not known
% explicitly (depends on the degree, among other things), it is found
% by numerical optimization. The residues are obtained by the interpolation condition.

mp.Digits(128); % set working precision to 128 digits

x = x(:); t = t(:).';
E = f(t,x);

% obtain a refined pole interval s
if 1
    
    s = fminsearch(@(ss) fun(ss, E,x,m),s0);
    
end

% Find poles and interpolation nodes from the refined condenser
[interp,~,~,pols] = dkz09_mapped2(m, -10^s(2), -10^s(1)); 
interp = interp(:);
C_sub = 1./(mp(interp)-mp(pols));
E_sub = f(t,interp);
res = C_sub\mp(E_sub); % obtain residues
C = 1./(mp(x)-mp(pols));
r = C*res;  % rational approximants on x at t
r = double(r);  % convert to double

function val = fun(s,E,x,m)
    [intp,~,~,pols] = dkz09_mapped2(m, -10^s(2), -10^s(1)); 
     % poles (pols) and interpolation nodes (intp) from a given condenser
    intp = intp(:);
    C_sub = 1./(mp(intp)-mp(pols));  % sub Cauchy matrix for interpolation
    E_sub = f(t,intp);
    coeff = C_sub\mp(E_sub);         % residues
    %coeff = double(coeff);
    C = 1./(mp(x)-mp(pols));         % full Cauchy matrix for evaluation
    %C = 1./(x-pols);
    R = E - C*coeff;                 % error matrix
  
    val = log10(max(vecnorm(double(R), inf)));


end
end