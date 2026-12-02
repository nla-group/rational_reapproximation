function [pols, interp,s,nf] = reapprox_scalar_2(m, s0, v)
% Input: degree of shared-pole approximants (m), initial guess of pole
% interval (s0), the set of precomputed optimal poles (for example, CF/AAA)

% Output: poles (pols), interpolation nodes (interp), refined pole-interval (s), nodal function (nf) 
% for the time-uniform partial fraction approximation of exp(-tx) on a possibly 
% unbounded positive interval x. Here, t should be a positive bounded time interval.

% The poles and interpolation nodes are obtained by solving a Zolotarev 
% approximation problem on the condenser [-inf,0] U [c,d]. As the interval 
% [c,d] is not known explicitly (depends on the degree, among other things), 
% it is found by numerical optimization, which maximizes the value of the 
% rational nodal function at the set of near optimal poles (v).

% options = optimset('MaxIter', 3000, 'TolX', 1e-8, 'TolFun', 1e-8);

% Obtain a refined pole interval s
if 1
    
    s = fminsearch(@(ss) fun(ss,m),s0);
    
end

% Find poles, interpolation nodes, and nodal function from a refined condenser
[interp,~,~,pols] = dkz09_mapped2(m, -10^s(2), -10^s(1)); 

nf = @(x) 1;
for j = 1:m
   nf = @(x) nf(x) .* (x - interp(j))./(x - pols(j));
end

%{
interp = interp(:);
pols = pols(:);
nf = @(x) prod(x-interp)./prod(x-pols);
%}

function val = fun(s,m)
    % poles (pols) and interpolation nodes (intp) from a given condenser
    [intp,~,~,pols] = dkz09_mapped2(m, -10^s(2), -10^s(1)); 
    intp = intp(:); 
    pols = pols(:);
    
    % nodal function as a function handle
    r = @(x) 1;
    for j = 1:m
        r = @(x) r(x) .* (x - intp(j))./(x - pols(j));
    end
    
    %r = @(x) prod(x-intp)./prod(x-pols);
    val = max(abs(1./r(v)),[],'all');


end

end