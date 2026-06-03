clc, clear;

function fty = f(tm, ym)
  fty = 0.5*tm-0.5*ym;
endfunction

function lty = recta(ym, omega, k1, k2)
  lty = ym + (1-omega)*k1 + omega*k2;
endfunction

h = 0.1;
omega = 0.5;

x = 0:h:10;
long_x = length(x);

y = 0:h:10;
y(1) = 4;

for i=2:long_x
  k1 = h * (f(x(i-1), y(i-1)));
  xg = x(i-1) + h/(2*omega);
  yg = y(i-1) + k1/(2*omega);
  k2 = h * f(xg, yg);
  y(i) = recta(y(i-1), omega, k1, k2);
endfor

disp(y);
plot(x,y);

