clc, clear;

function rdo = f(t, y)

  w = y(1);
  P = y(2);

  rdo = [-0.15*w+0.002*P+1+0.5*cos(0.15*t);
          -0.3*P+0.5*w];

endfunction

dt = 0.1;

t = 0:dt:120;

N = length(t);

omega = 0.5;

y = zeros(2, N);

y(:,1) = [30;
          10];

for i=2:N
  k1 = dt * f(t(i-1), y(:, i-1));
  xg = t(i-1) + dt/(2*omega);
  yg = y(:, i-1) + k1/(2*omega);
  k2 = dt * f(xg,yg);
  y(:, i) = y(:, i-1) + (1-omega)*k1+omega*k2;
endfor

w = y(1, :);
P = y(2, :);

plot(t,w,t,P);

[maxP, idxT] = max(P);

disp("El valor mas grande de P es: ");
disp(maxP);
disp("Encontrado en el indice de tiempo del vector t: ");
disp(idxT);
disp("Correspondiente al tiempo t: ")
disp(t(idxT));

dPdt = zeros(1,N);

%Derivada numerica

for i=1:N
  if (i == 1)
    dPdt(i) = (1/(dt*2)) * (-3*P(i)+4*P(i+1)-P(i+2));
  elseif (i == N)
    dPdt(i) = (1/(dt*2)) * (3*P(i)-4*P(i-1)+P(i-2));
  else
    dPdt(i) = (1/(dt*2)) * (P(i+1) - P(i-1));
  endif
endfor

%Integracion
I = dPdt(1) + dPdt(N);

for i=2:N-1
  if (mod(i,2) == 0)
    I += 4 * dPdt(i);
  else
    I += 2 * dPdt(i);
  endif
endfor

I *= dt/3;

%Cálculo del error
AT = P(N)-P(1);
error = abs(((I - AT)/AT))*100

