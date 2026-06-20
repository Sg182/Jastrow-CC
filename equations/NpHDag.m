function output = NpHDag(eta, eps, N, G, alpha1, alpha2, p)
% This function calculates <AGP| Np (e -J H eJ) |AGP>.
%       eta: The normalized germinal coefficients; 1xM array,
%            where M is the number of orbitals.
%       eps: the diaginal energy; 1xM array.
%       N: the number of paits; an integer.
%       G: is the coefficient multiplying the 2 body part ; an integer. 
%       alpha1: Is the rank 1 alphas associated with J1; 1xM array.
%       alpha2: Is the rank 2 alphas associated with J2;  MxM matrix.
%--------------------------------------------------------------------------
% Definitions: 
M = length(eta);        % The number of orbitals.
%--------------------------------------------------------------------------
% The one-body part
oneBody = 0;
for q=1:M
    oneBody = oneBody + eps(q)*NpNq(eta, N, [p,q]);
end
%--------------------------------------------------------------------------
% The two-body part
twoBody = 0;
for q=1:M
    for r=1:M
        % Calculates the eta-tilde's and x's:
        % eta_tilde = eta.*(exp(2*alpha2(r,:))./exp(2*alpha2(q,:)));
        eta_tilde = eta.*(exp(2*alpha2(q,:))./exp(2*alpha2(r,:)));
        x = eta.*eta_tilde;
        % Carrys out the sum:
        if p==q
%             twoBody = twoBody + eta(p)*eta_tilde(r)*...
%                       exp(2*alpha2(q,r) + alpha1(r)-alpha1(q))*...
%                       AGP_Overlap_sumESF(x, N-1, [p,r]);
            twoBody = twoBody + eta(p)*eta_tilde(r)*...
                      exp(-2*alpha2(q,r) + alpha1(q)-alpha1(r))*...
                      AGP_Overlap_sumESF(x, N-1, [p,r]);
        elseif p~=r
%             twoBody = twoBody + ...
%                       eta(p)*eta(q)*eta_tilde(p)*eta_tilde(r)*...
%                       exp(2*alpha2(q,r) + alpha1(r)-alpha1(q))*...
%                       AGP_Overlap_sumESF(x, N-2, [p,q,r]);
            twoBody = twoBody + ...
                      eta(p)*eta(q)*eta_tilde(p)*eta_tilde(r)*...
                      exp(-2*alpha2(q,r) + alpha1(q)-alpha1(r))*...
                      AGP_Overlap_sumESF(x, N-2, [p,q,r]);
        else % Do nothing b/c the overlap is zero
        end
    end
end
%--------------------------------------------------------------------------
% <NpH> = 1Body - G*2body
output = oneBody - G*twoBody;
end
