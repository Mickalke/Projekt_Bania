function dx = rhs(~,x,p)
if nargin < 3
    p = parameters();
end
if ~ismatrix(x) || size(x,1) ~= 6 || ~isreal(x) || any(~isfinite(x(:)))
    error('rhs:State','Stan musi być skończoną macierzą rzeczywistą 6 x N.');
end
X = x(1,:); Y = x(2,:); Z = x(3,:);
d = X.^2 + Y.^2;
z2 = Z.^2;
r = sqrt(d + z2);
if any(r == 0)
    error('rhs:Radius','Pole grawitacyjne jest osobliwe w środku Ziemi.');
end

f0 = -p.mu ./ r.^3;
f2 = p.J2 ./ r.^7;
f3 = p.J3 ./ r.^9;
xy = f0 + f2.*(6*z2 - 1.5*d) + f3.*Z.*(10*z2 - 7.5*d);
az = Z.*(f0 + f2.*(3*z2 - 4.5*d)) + f3.*(4*z2.*(z2 - 3*d) + 1.5*d.^2);

w = p.omega;
dx = [x(4:6,:);
      X.*(xy + w^2) + 2*w*x(5,:);
      Y.*(xy + w^2) - 2*w*x(4,:);
      az];
end
