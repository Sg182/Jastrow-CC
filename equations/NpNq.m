function output = NpNq(eta, N, list)
% Calculates the <AGP|NpNq|AGP>
%       eta: The normalized germinal coefficient
%       N: number of pairs.
%       list: should contain the index [p,q] of Np and Nq.
%--------------------------------------------------------------------------
p = list(1);
q = list(2);
switch length(unique(list))
    case 1
        output = Np(eta, N, p);
    case 2
        output = eta(p)^2*eta(q)^2*AGP_Overlap_sumESF(eta.^2, N-2, [p,q]);
    otherwise
        error('The third argument must contain at most 2 elements')
end
end