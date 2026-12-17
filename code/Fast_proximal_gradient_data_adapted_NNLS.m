% FAST Proximal gradient Data Adaptive Sparse Nonegative Least Squares (NNLS)
%  
% (c) Ivica Kopriva, August 2026.
%
% Data adaptive regularization function imposed on vector x in:
%
% min 1/2(b-Ax).^2 + iC(x) + alpha*h(delta,n)(x) such that x>=0, 
%
% INPUTS:
% b: Nx1 vector of measurements
% A: NxM system matrix
% alpha: regularization constant
% h(delta,n): weakly convex surrogate of L0 quasi-norm
% h(delta,n)(x) = 1-exp(-delta*abs(x)).^n sucht that: delta>0, n>=1.
%
% X: DxN data matrix with N samples and D features
%   lambda: regularization constant related to sparsity induced regualrizer 
%   opts:  Structure value with following fields:
%          opts.alpha:    regularization constant
%          opts.delta: delta>0
%          opts.n: n>=1
%          opts.error_bound: error bound for convergence
%          opts.iter_max:  maximal number of iteration
%          opts.scaling:  scaling of regularization constant with delta
%
% OUTPUTS:
%   x: Mx1 vector of coefficients
%   error: ||b-Ax||
%
% Ivica Kopriva, April 2026.

function [y, error] = Fast_proximal_gradient_data_adapted_NNLS(b,A,opts)

if ~exist('opts', 'var')
    opts = [];
end

% default parameters
err_thr = 1e-12;
scaling = false;

if isfield(opts, 'alpha');      alpha = opts.alpha;      end
if isfield(opts, 'delta');  delta = opts.delta; end  % parameter delta>0
if isfield(opts, 'n');  n = opts.n; end  % parameter n>=1
if isfield(opts, 'iter_max');    iter_max = opts.iter_max;    end
if isfield(opts, 'err_thr');    err_thr = opts.err_thr;    end
if isfield(opts, 'scaling'); scaling = opts.scaling; end

%% Checkings
if delta <= 0
    fprintf('delta parameter has to be positive !!!')
    return
elseif n<1
    fprintf('n parameter has to greater than or equal to 1 !!!')
    return
end

%% initialization

[N,M]=size(A);

% initial value of the solution vector
x = zeros(M,1); 
y = x;

% Fixed step size 1/Lipschitz constant
step_size = 1/max(eig(transpose(A)*A)); 
tk=1;
tk_m1=tk;
tk_p1 = (1 + sqrt(1 + 4*tk*tk))/2;

not_converged = 1;
iter=1;

err1_all =  [];

while not_converged
    Residual = A*y-b;
    Gradient = A'*Residual;
    step = y - step_size*Gradient;
    tk_m1 = tk;
    temp= tk;
    tk = tk_p1;
    tk_p1 = (1 + sqrt(1 + 4*temp*temp))/2;
    x_1=x;
    x = max(0,prox_f_delta_n(step,delta,n,alpha,scaling));
    y = x + (tk_m1/tk_p1)*(x-x_1);

    err_1 = norm(x-x_1)/norm(x);
    err_1_all(iter)=err_1;
    iteration(iter)=iter;

    % check convergence
    if err_1<err_thr  
        not_converged=0;
        iter;
    elseif iter>=iter_max
        not_converged = 0;
    else
        iter = iter+1;
    end
end
error = norm(b-A*x);
end

function [x] = prox_f_delta_n(z,delta,n,tau,scaling)

if scaling
    tau = tau/delta;
end

if n==1   % analytical solution
    fi = (1/delta)*(1 + log(tau*delta*delta));
    y = -(tau*delta*delta*exp(-delta*abs(z)));
    x_1 = (1/delta)*lambertw(0,y) + abs(z);
    L_x1_x = 0.5*power(x_1-abs(z),2) + tau*(1-exp(-delta*abs(x_1)));
    L_x = z.*z/2;

    I1=sign((sign(abs(z)-fi) + 1));
    I2=sign((sign(L_x-L_x1_x) + 1));

    x = I2.*(I1.*(sign(z).*(lambertw(0,y)/delta +abs(z))));
else    % numerical solution
    u2 = power((n-1)/delta/n,1/n);
    M = size(z,1);
    u2_vec = ones(M,1)*u2;
    fun = @(u)power(u-abs(z),2)/2 + tau*(1-exp(-delta*power(abs(u),n)));
    u_opt_1=lsqnonlin(fun,u2_vec/2,[],[],optimoptions('lsqnonlin','Display','none')); %,optimoptions('fsolve','Display','iter','Algorithm','trust-region')); %'levenberg-marquardt'));
    u_opt_2=lsqnonlin(fun,abs(z),[],[],optimoptions('lsqnonlin','Display','none'));
    u0 = u_opt_1;
    L_min_1 =  z.*z/2 + u0.*u0/2 - u0.*abs(z) + tau*(1-exp(-delta*power(u0,n)));
    u0 = u_opt_2;
    L_min_2 =  z.*z/2 + u0.*u0/2 - u0.*abs(z) + tau*(1-exp(-delta*power(u0,n)));

    Lmin_1m2 = L_min_1 - L_min_2;
    sign_1 = abs(sign(sign(Lmin_1m2) - 1));
    sign_2 = double(not(sign_1));
    x = sign_1.*(sign(z).*u_opt_1);
    x = x + sign_2.*(sign(z).*u_opt_2);
end

end

