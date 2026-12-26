function p = parameters()
p.mu = 398600.4415;
p.Re = 6378.1363;
p.omega = 2*pi/86164.09092;
p.J2 = -p.mu * (-0.1082635854e-2) * p.Re^2;
p.J3 = -p.mu * 0.2532435346e-5 * p.Re^3;

p.G = [zeros(3); 4.52e-5*eye(3)];
p.C = [eye(3), zeros(3)];
p.Sv = (3e-3)^2 * eye(3);
p.hMax = 0.05;
end
