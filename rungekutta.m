clc, clear;

function fxy = f(t,y)
  fxy = (1/2)*t-(1/2)*y;
endfunction

function [xg,yg] = calc_aux(absc_ant, ord_ant)
  omega = 1/2;
  xg = absc_ant + 0.1/(2*omega);
  k1 = 0.1 * f(absc_ant, ord_ant);
  yg = ord_ant + k1/(2*omega);
endfunction

h=0.1;
omega = 1/2;

vector_x = 0:h:10;
vector_y = zeros(length(vector_x),1);
vector_y(1) = 4;
long_x = length(vector_x);

for i=2:long_x
  k1 = h * f(vector_x(i-1), vector_y(i-1));
  [xg,yg] = calc_aux(vector_x(i-1),vector_y(i-1));
  k2 = h*f(xg,yg);
  vector_y(i) = vector_y(i-1) + (1-omega)*k1 + omega*k2;
endfor

disp(vector_y);
yexacto = 6*e.^(-vector_x/2) - 2 .+ vector_x;
plot(vector_x, vector_y,vector_x, yexacto);

