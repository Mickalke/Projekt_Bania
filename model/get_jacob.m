function A = get_jacob(~,x,p)
if nargin < 3
    p = parameters();
end
if ~isequal(size(x),[6 1]) || ~isreal(x) || any(~isfinite(x))
    error('get_jacob:State','Wymagany jest jeden skończony stan rzeczywisty 6 x 1.');
end
q = x(1:3);
X = q(1); Y = q(2); Z = q(3);
d = X^2 + Y^2;
z2 = Z^2;
r2 = d + z2;
if r2 == 0
    error('get_jacob:Radius','Jakobian nie istnieje w środku Ziemi.');
end
r = sqrt(r2);

u = 6*z2 - 1.5*d;
q2 = [X*u; Y*u; Z*(3*z2 - 4.5*d)];
D2 = [u-3*X^2, -3*X*Y, 12*X*Z;
      -3*X*Y, u-3*Y^2, 12*Y*Z;
      -9*X*Z, -9*Y*Z, 9*z2-4.5*d];

v = 10*z2 - 7.5*d;
q3 = [X*Z*v; Y*Z*v; 4*z2*(z2-3*d) + 1.5*d^2];
D3 = [Z*(v-15*X^2), -15*X*Y*Z, X*(v+20*z2);
      -15*X*Y*Z, Z*(v-15*Y^2), Y*(v+20*z2);
      6*X*(d-4*z2), 6*Y*(d-4*z2), 16*Z*(z2-1.5*d)];

B = -p.mu/r^3 * (eye(3) - 3*(q*q.')/r2) ...
    + p.J2/r^7 * (D2 - 7*q2*q.'/r2) ...
    + p.J3/r^9 * (D3 - 9*q3*q.'/r2);
w = p.omega;
A = [zeros(3), eye(3);
     B + diag([w^2,w^2,0]), [0,2*w,0; -2*w,0,0; 0,0,0]];
end
