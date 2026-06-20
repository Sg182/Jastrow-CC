function output = HNp(eta, eps, N, G, alpha1, alpha2, p)

% Definitions: 
M = length(eta);        % The number of orbitals.

% sum[q] e(q)<NqNp>
oneBody = 0;
for q=1:M
    oneBody = oneBody + eps(q)*NpNq(eta, N, [q,p]);
end

% sum[q,r] <P!qPr Np> = sum[q,r] <P!qPr> d(p,r) + P!q Np Pr
twoBody = 0;
for q=1:M
    for r=1:M
        x = eta.*exp(alpha2(r,:)-alpha2(q,:)); 
        x2 = x.^2;
        if p==r
             twoBody = twoBody + x(q)*x(r)*AGP_Overlap_sumESF(x2,N-1,[q,r]);
            elseif p~=q
                twoBody = twoBody + x(q)*(x(p)^2)*x(r)*AGP_Overlap_sumESF(x2,N-2,[p,q,r]);
        end
    end 
end

% % sum[q,r] <Np P!qPr> = sum[q,r] <P!qPr> d(p,q) + P!qNpPr
% twoBody = 0;
% for q=1:M
%     for r=1:M
%         x = eta.*exp(alpha2(r,:)-alpha2(q,:)); 
%         x2 = x.^2;
%         if p==q
%              twoBody = twoBody + x(q)*x(r)*AGP_Overlap_sumESF(x2,N-1,[p,r]);        
%             elseif p~=r
%                 twoBody = twoBody + x(q)*(x(p)^2)*x(r)*AGP_Overlap_sumESF(x2,N-2,[p,q,r]);
%         end
%     end 
% end

output = oneBody - G*twoBody;
end