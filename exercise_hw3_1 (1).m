% Chapter 2.2 Exercise: parallel RLC, find w such that Z = 75 ohm
% Newton-Raphson (w0 = 100) and Secant (w(i-1) = 100, w(i) = 120)
% Round to 4 d.p.; stop when error < 0.1 %
clear; clc;
R = 225; C = 0.6e-6; L = 0.5; Z = 75;

% f(w) = Z*sqrt(1/R^2 + (wC - 1/(wL))^2) - 1   (same root as 1/Z = sqrt(...))
A  = @(w) w*C - 1./(w*L);
S  = @(w) sqrt(1/R^2 + A(w).^2);
f  = @(w) Z*S(w) - 1;
df = @(w) Z*A(w).*(C + 1./(w.^2*L))./S(w);   % f'(w)

%% Newton-Raphson
w = 100; ea = Inf; i = 0;
fprintf('Newton-Raphson\n  i       w_i      f(w_i)    RHS: f''(w_i)     w_i+1    ea(%%)\n');
while ea >= 0.1 && i < 50
    i = i + 1;
    fw = round(f(w),4); dfw = round(df(w),4);
    wn = round(w - fw/dfw, 4);
    ea = round(abs((wn - w)/wn)*100, 4);
    fprintf('%3d %10.4f %10.4f %10.4f %12.4f %9.4f\n', i, w, fw, dfw, wn, ea);
    w = wn;
end
fprintf('w = %.4f rad/s after %d iterations\n\n', w, i);

%% Secant
x0 = 100; x1 = 120; ea = Inf; i = 0;
fprintf('Secant\n  i   w_(i-1)      w_i   f(w_(i-1))    f(w_i)    w_(i+1)   ea(%%)\n');
while ea >= 0.1 && i < 50
    i = i + 1;
    f0 = round(f(x0),4); f1 = round(f(x1),4);
    x2 = round(x1 - f1*(x1 - x0)/(f1 - f0), 4);
    ea = round(abs((x2 - x1)/x2)*100, 4);
    fprintf('%3d %9.4f %9.4f %10.4f %10.4f %10.4f %8.4f\n', i, x0, x1, f0, f1, x2, ea);
    x0 = x1; x1 = x2;
end
fprintf('w = %.4f rad/s after %d iterations\n', x1, i);
