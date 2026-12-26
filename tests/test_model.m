function test_model(dataFile)
root = fileparts(fileparts(mfilename('fullpath')));
oldPath = path;
cleanup = onCleanup(@() path(oldPath));
addpath(fullfile(root,'model'));

x = [-3109.6555; -2035.05436; 5856.01592; 3.99395078; 5.21964555; 3.934818275];
p = parameters();
assert(isequal(p.C, [eye(3), zeros(3)]));
assert(norm(p.Sv - 0.003^2*eye(3),'fro') < 1e-18);
assert(isequal(p.G, [zeros(3); 4.52e-5*eye(3)]));
a = [0.004446784916449464; 0.001829443700560108; -0.006990797824571297];
dx = rhs(0,x,p);
assert(norm(dx - [x(4:6); a],inf) < 1e-14);
assert(isequal(dx,rhs(0,x)));
assert(norm(rhs(0,[x,x],p) - [dx,dx],'fro') < 1e-14);
fprintf('OK: parametry i dynamika ECEF\n');

states = [x, [7000;0;0;0;7;1], [0;0;-6900;7;1;0], [2000;-5600;-3600;3;2;6]];
maxErr = 0;
for state = states
    A = get_jacob(0,state,p);
    J = zeros(6);
    for j = 1:6
        delta = zeros(6,1);
        delta(j) = 0.01;
        J(:,j) = (rhs(0,state+delta,p) - rhs(0,state-delta,p))/(2*delta(j));
    end
    assert(norm(A(1:3,:) - J(1:3,:),'fro') < 1e-11);
    maxErr = max(maxErr, max(abs(A(4:6,:) - J(4:6,:)),[],'all'));
end
assert(maxErr < 1e-13);
assert(isequal(get_jacob(0,x),get_jacob(0,x,p)));
fprintf('OK: jakobian, maks. różnica w dolnych wierszach = %.4e\n',maxErr);

[y,n] = rk4(@(t,~) 3*t^2, 1, 1.26, 1);
assert(n == 6 && abs(y - 1.26^3) < 1e-13);
[z,n] = rk4(@(t,z) rhs(t,z,p), 5, 5, x);
assert(n == 0 && isequal(z,x));
assertError(@() rk4(@rhs,2,1,x),'rk4:TimeOrder');
assertError(@() rk4(@rhs,0,1,x,0.1),'rk4:Step');
assertError(@() rk4(@(~,y) y.',0,1,x),'rk4:Shape');
assertError(@() rk4(@(~,y) y*NaN,0,1,x),'rk4:InvalidState');
assertError(@() rhs(0,zeros(6,1)),'rhs:Radius');
assertError(@() get_jacob(0,zeros(6,1)),'get_jacob:Radius');
fprintf('OK: nieregularne czasy, powtórzenie czasu i błędne wejścia\n');

e1 = abs(rk4(@(~,y) y,0,1,1,p.hMax) - exp(1));
e2 = abs(rk4(@(~,y) y,0,1,1,p.hMax/2) - exp(1));
order = log2(e1/e2);
assert(abs(order - 4) < 0.1);
fprintf('OK: błędy RK4 %.6e, %.6e, rząd %.4f\n',e1,e2,order);

S = eye(6);
z0 = [x; S(:)];
z = rk4(@(~,z) -z,0,0.26,z0);
assert(isequal(size(z),[42,1]) && norm(z - exp(-0.26)*z0)/norm(z0) < 1e-8);
fprintf('OK: całkowanie stanu 42 x 1\n');

f = @(t,z) rhs(t,z,p);
[xf,n] = rk4(f,0,60,x,p.hMax);
[~,ref] = ode45(f,[0 60],x,odeset('RelTol',1e-12,'AbsTol',1e-13));
diffEnd = xf - ref(end,:).';
dr = norm(diffEnd(1:3));
dv = norm(diffEnd(4:6));
assert(n == 1200 && dr < 1e-7 && dv < 1e-10);
fprintf('OK: RK4 vs ode45 po 60 s: %.4e km, %.4e km/s\n',dr,dv);

if nargin == 1
    data = load(dataFile,'-mat','t','y','v','s');
    idx = find(data.s == 0);
    [dt,k] = max(diff(data.t(idx)));
    i = idx(k); j = idx(k+1);
    x0 = [data.y(i,:),data.v(i,:)].';
    [xf,n] = rk4(f,data.t(i),data.t(j),x0,p.hMax);
    [~,ref] = ode113(f,[data.t(i),data.t(j)],x0,odeset('RelTol',1e-12,'AbsTol',1e-13));
    diffEnd = xf - ref(end,:).';
    dr = norm(diffEnd(1:3));
    dv = norm(diffEnd(4:6));
    assert(n == ceil(dt/p.hMax) && dr < 1e-4 && dv < 1e-7);
    fprintf('OK: RK4 vs ode113, %.6f s, %d kroków: %.6e km, %.6e km/s\n',dt,n,dr,dv);
end
end

function assertError(fun,id)
try
    fun();
catch err
    assert(strcmp(err.identifier,id),'Nieoczekiwany błąd: %s',err.message);
    return
end
error('test_model:NoError','Brak oczekiwanego błędu %s.',id);
end
