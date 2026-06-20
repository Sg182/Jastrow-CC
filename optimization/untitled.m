func = @(x) x(1)*x(2) + x(2) + 2*x(1);
x0 = [2, -3];

ModifiedBroyden(func , x0)