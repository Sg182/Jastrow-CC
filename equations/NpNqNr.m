function output = NpNqNr(eta, N, list)
% Calculates the <AGP|NpNq|AGP>
%       eta: The normalized germinal coefficient
%       N: number of pairs.
%       list: should contain the index [p,q,r] of Np, Nq and Nr.
%--------------------------------------------------------------------------
p = list(1);
q = list(2);
r = list(3);
switch length(unique(list))
    case 1
        output = Np(eta, N, p);
    case 2
        output = eta(p)^2*eta(q)^2*AGP_Overlap_sumESF(eta.^2, N-2, [p,q]);
    case 3
        output = eta(p)^2*eta(q)^2*eta(r)^2*...
                 AGP_Overlap_sumESF(eta.^2, N-3, [p,q,r]);
    otherwise
        error('The third argument must contain at most 3 elements')
end
end