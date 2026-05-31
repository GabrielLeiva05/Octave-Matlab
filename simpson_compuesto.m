clc,clear;

h = pi/4;

x = 0:h:pi;
fx = sin(x);

long_fx = length(fx);

I = fx(1) + fx(long_fx);

suma_impares = 0 % Representan indices pares en octave
suma_pares = 0 % Representan indices impares en octave

for i=2:long_fx
  if (mod(i,2) == 0)
    suma_impares += fx(i);
  else
    suma_pares += fx(i);
  endif
endfor

suma_impares *= 4;
suma_pares *= 2;

I += suma_impares;
I += suma_pares;
I = (h/3) * I;

disp(I);

plot(x, fx);


