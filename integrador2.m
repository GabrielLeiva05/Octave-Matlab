%EJERCICIO INTEGRADOR 2

clc, clear;

L = 100;
T = 10000;
m = 0.8;

dr = L/6;

K = (T/dr^2)*[
 4/3   -4/3      0       0       0;
-3/4    2      -5/4      0       0;
 0     -5/6      2      -7/6     0;
 0       0     -7/8      2      -9/8;
 0       0       0     -9/10      2
];

M = m*eye(5);

A = inv(K)*M;

x = ones(5,1);
x = x./norm(x,inf);

tol = 1e-3;
error = 1;

while (error>tol)
  z = A*x;
  z_norm = z ./norm(z,inf) ;
  lambda = z./x;
  error = max(abs(A*z_norm-max(lambda)*z_norm));
  x = z_norm;
endwhile

omega2max = max(1./lambda);
omega2min = min(1./lambda);

disp(["El mayor autovalor w^2 es: ", num2str(omega2max)]);
disp(["El menor autovalor w^2 es: ", num2str(omega2min)]);

%MENOR PERIODO NATURAL
omega_max = sqrt(omega2max);
p_nat = (2*pi)/omega_max;

disp("El menor periodo natural es: ");
disp(p_nat);

%Mostramos phi
phi0 = (4*x(1)-x(2))/3;

phi = [phi0;
       x;
       0];

disp("Phi es: ");
disp(phi);

%Integral
r = 0:dr:L;

phi_d = zeros(length(phi),1);

for i=1:length(phi)
  if (i==1)
    phi_d(i) = (-3*phi(i)+4*phi(i+1)-phi(i+2))/(2*dr);
  elseif (i==length(phi))
    phi_d(i) = (3*phi(i)-4*phi(i-1)+phi(i-2))/(2*dr);
  else
    phi_d(i) = (phi(i+1)-phi(i-1))/(2*dr);
  endif
endfor

e = T*(phi_d.^2).*(2*pi*r)';

I = e(1)+e(end);

for i=2:length(e)-1
  if (mod(i,2)==0)
    I += 4*e(i);
  else
    I += 2*e(i);
  endif
endfor

I *= dr/3;

disp(["La integral es: ", num2str(I)]);
