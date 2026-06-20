function eta = gem_normnalizer(x, N)
x2 = abs(x).^2;
norm = (SumESF(x2, N))^(1/(2*N));
eta = x./norm ;
end