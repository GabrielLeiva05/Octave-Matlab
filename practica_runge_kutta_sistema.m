clc, clear;

function pendientes = f(ym, g, L)
  pendientes = [0 1 ;
                -g/L 0 ] * ym;
endfunction
g = 9.8;
L = 1;
h = 0.1;
t = 0:h:1;
long_t = length(t);
y = zeros(2, long_t);
y(:,1) = [0;2];

for i=2:long_t
  k1 = f(y(:,i-1), g, L);
  k2 = f(y(:,i-1) + (h/2)*k1, g, L);
  k3 = f(y(:,i-1) + (h/2)*k2, g, L);
  k4 = f(y(:, i-1) + h*k3, g, L);
  y(:,i) = y(:,i-1)+ (h/6)*(k1+2*k2+2*k3+k4);
endfor

plot(t,y);
