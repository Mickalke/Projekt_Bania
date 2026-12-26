function [y,n] = rk4(f,t0,t1,y0,hMax)
if nargin < 5
    hMax = 0.05;
end
validateattributes(t0,{'double'},{'real','finite','scalar'});
validateattributes(t1,{'double'},{'real','finite','scalar'});
validateattributes(y0,{'double'},{'real','finite','nonempty'});
if ~isscalar(hMax) || ~isreal(hMax) || ~isfinite(hMax) || hMax <= 0 || hMax > 0.05
    error('rk4:Step','Krok maksymalny musi należeć do (0, 0.05] s.');
end
if t1 < t0
    error('rk4:TimeOrder','Koniec przedziału jest wcześniejszy niż początek.');
end

y = y0;
n = ceil((t1 - t0)/hMax);
if n == 0
    return
end
h = (t1 - t0)/n;
for i = 1:n
    t = t0 + (i-1)*h;
    k1 = f(t,y);
    if ~isequal(size(k1),size(y))
        error('rk4:Shape','Pochodna musi mieć taki sam rozmiar jak stan.');
    end
    k2 = f(t + h/2, y + (h/2)*k1);
    k3 = f(t + h/2, y + (h/2)*k2);
    k4 = f(t + h, y + h*k3);
    y = y + (h/6)*(k1 + 2*k2 + 2*k3 + k4);
    if ~isreal(y) || any(~isfinite(y(:)))
        error('rk4:InvalidState','Niepoprawny stan po kroku %d (t = %.12g s).',i,t+h);
    end
end
end
