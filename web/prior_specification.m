function [m, s, info] = prior_specification(varargin)
% Mean and standard deviation to declare in the estimated_params block of
% Dynare, for a prior distribution defined by any two of its characteristics.
%
%   [m, s] = prior_specification(distribution='beta', mode=0.8, quantile=[0.95, 0.95]);
%
% or, with Octave and with MATLAB before R2021a,
%
%   [m, s] = prior_specification('distribution', 'beta', 'mode', 0.8, 'quantile', [0.95, 0.95]);
%
% KEYWORDS
%   distribution   'beta', 'gamma', 'inv_gamma' (or 'inv_gamma1'), 'inv_gamma2',
%                  'normal', 'uniform' or 'weibull'.
%   mean, mode     Scalars.
%   std            Positive scalar, may be Inf for the inverse gamma distributions.
%   quantile       [p, x] means that P(X <= x) = p. Two quantiles are given in two
%                  rows: [p1, x1; p2, x2].
%   interval       [x1, x2], with
%   probability    P(x1 <= X <= x2), the remaining probability being equally
%                  split between both sides.
%   lower_bound    Lower bound of the support (default: 0 for the beta, gamma, inverse
%                  gamma and Weibull distributions, -Inf for the normal distribution).
%   upper_bound    Upper bound of the support, for the beta (default: 1) and
%                  normal (default: Inf) distributions.
%
% Exactly two characteristics are required. A quantile is one characteristic, an
% interval is two.
%
% OUTPUTS
%   m, s   Values to declare in Dynare. They are the mean and the standard deviation
%          of the prior, except if the normal distribution is truncated: they are then
%          the parameters of the untruncated distribution.
%   info   Structure: hyperparameters, mean, std, mode and support of the prior, and
%          several (true if other distributions of the family have the same two
%          characteristics; the least dispersed one is returned, unless std is given).
%
% Without output argument, a summary is displayed.
%
% This function does not need any toolbox. It is not part of Dynare. It comes with the
% note https://stephane-adjemian.fr/posts/lois-a-priori-dans-dynare/

% Written by Stéphane Adjemian, in the public domain (CC0 1.0).

[name, c, lb, ub] = read_arguments(varargin);

check_location(name, c, lb, ub)

several = false;
switch name
  case {'gamma', 'inv_gamma1', 'inv_gamma2', 'weibull'}
    [h, several] = scale_family(name, c, lb);
  case 'beta'
    [h, several] = beta_family(c, lb, ub);
  case 'normal'
    [h, several] = normal_family(c, lb, ub);
  case 'uniform'
    h = uniform_family(c);
    lb = h(1);
    ub = h(2);
end

info = describe(name, h, lb, ub);
info.several = several;
given = [c.type];
if any(given=='s')
    info.std = c(given=='s').value; % Matters if the standard deviation is infinite.
end

m = info.mean;
s = info.std;
if strcmp(name, 'normal')
    m = h(1);
    s = h(2);
end

if several
    warning('prior_specification:Several', 'Several %s distributions have these characteristics.', name)
end
if isinf(s) && ~any(given=='s')
    warning('prior_specification:InfiniteVariance', ...
            ['The variance of this distribution is infinite: it cannot be declared in Dynare, which sets nu=%d ' ...
             'if the standard deviation is infinite (here nu=%g).'], 2+2*strcmp(name, 'inv_gamma2'), h(1))
end

if ~nargout
    display_summary(name, c, lb, ub, m, s, info)
    clear m s info
end

end


% --- Arguments ---------------------------------------------------------------

function [name, c, lb, ub] = read_arguments(args)
% c is an array of two structures, with fields type ('m' for the mean, 's' for the
% standard deviation, 'o' for the mode, 'q' for a quantile), value and p (the order of
% the quantile), in this order.
keywords = {'distribution', 'mean', 'std', 'mode', 'quantile', 'interval', 'probability', 'lower_bound', 'upper_bound'};
hint = sprintf(['The arguments are keywords followed by their values:\n\n' ...
                '  prior_specification(''distribution'', ''beta'', ''mean'', 0.8, ''std'', 0.1)\n\n' ...
                'The syntax distribution=''beta'' requires MATLAB R2021a or later, and does not work with Octave.']);
if isempty(args)
    fail('Arguments', 'Arguments are missing. %s', hint)
end
o = struct();
for i = 1:2:numel(args)
    key = args{i};
    if ~(ischar(key) || (isa(key, 'string') && isscalar(key))) || ~any(strcmp(char(key), keywords))
        if ischar(key) || (isa(key, 'string') && isscalar(key))
            fail('Arguments', 'Unknown keyword ''%s''. The keywords are: %s.\n%s', char(key), strjoin(keywords, ', '), hint)
        end
        fail('Arguments', 'Argument %d should be a keyword. %s', i, hint)
    end
    key = char(key);
    if i==numel(args)
        fail('Arguments', 'The value of ''%s'' is missing.', key)
    end
    if isfield(o, key)
        fail('Arguments', 'Keyword ''%s'' is given twice.', key)
    end
    o.(key) = args{i+1};
    if ~strcmp(key, 'distribution') && ~(isnumeric(o.(key)) && isreal(o.(key)) && ~any(isnan(o.(key)(:))))
        fail('Arguments', 'The value of ''%s'' must be numeric.', key)
    end
    if ~any(strcmp(key, {'distribution', 'quantile', 'interval'})) && ~isscalar(o.(key))
        fail('Arguments', 'The value of ''%s'' must be a scalar.', key)
    end
end

% Distribution.
if ~isfield(o, 'distribution') || ~(ischar(o.distribution) || isa(o.distribution, 'string'))
    fail('Arguments', 'The name of the distribution is missing. %s', hint)
end
name = lower(char(o.distribution));
if strcmp(name, 'inv_gamma')
    name = 'inv_gamma1';
end
names = {'beta', 'gamma', 'inv_gamma1', 'inv_gamma2', 'normal', 'uniform', 'weibull'};
if ~any(strcmp(name, names))
    fail('Arguments', 'Unknown distribution ''%s''. The distributions are: %s.', name, strjoin(names, ', '))
end

% Support.
lb = 0;
ub = Inf;
if strcmp(name, 'normal')
    lb = -Inf;
elseif strcmp(name, 'beta')
    ub = 1;
end
if strcmp(name, 'uniform') && (isfield(o, 'lower_bound') || isfield(o, 'upper_bound'))
    fail('Arguments', 'The bounds of the uniform distribution are what this function computes. If they are known, declare them in Dynare.')
end
if isfield(o, 'upper_bound') && ~any(strcmp(name, {'beta', 'normal'}))
    fail('Arguments', 'The %s distribution has no upper bound.', name)
end
if isfield(o, 'lower_bound'), lb = double(o.lower_bound); end
if isfield(o, 'upper_bound'), ub = double(o.upper_bound); end
if lb>=ub || (~strcmp(name, 'normal') && isinf(lb)) || (strcmp(name, 'beta') && isinf(ub)) || lb==Inf || ub==-Inf
    fail('Arguments', 'The support [%g, %g] is not valid.', lb, ub)
end
if strcmp(name, 'uniform')
    lb = -Inf;
end

% Characteristics.
c = struct('type', {}, 'value', {}, 'p', {});
types = 'mso';
fields = {'mean', 'std', 'mode'};
for i = 1:3
    if isfield(o, fields{i})
        c(end+1) = struct('type', types(i), 'value', double(o.(fields{i})), 'p', NaN); %#ok<AGROW>
    end
end
q = zeros(0, 2);
if isfield(o, 'quantile')
    q = double(o.quantile);
    if size(q, 2)~=2 || isempty(q)
        fail('Arguments', 'A quantile is a probability followed by a value, [p, x]. Two quantiles are given in two rows, [p1, x1; p2, x2].')
    end
    if any(q(:,1)<=0 | q(:,1)>=1)
        fail('Arguments', 'The first element of a quantile [p, x] is a probability, strictly between 0 and 1.')
    end
end
if isfield(o, 'interval')~=isfield(o, 'probability')
    fail('Arguments', 'Keywords ''interval'' and ''probability'' must be used together.')
end
if isfield(o, 'interval')
    if numel(o.interval)~=2 || o.interval(1)>=o.interval(2)
        fail('Arguments', 'The interval must be [x1, x2], with x1<x2.')
    end
    if o.probability<=0 || o.probability>=1
        fail('Arguments', 'The probability must be strictly between 0 and 1.')
    end
    q = [q; [(1-double(o.probability))/2; (1+double(o.probability))/2], double(o.interval(:))];
end
q = sortrows(q);
for i = 1:size(q, 1)
    c(end+1) = struct('type', 'q', 'value', q(i,2), 'p', q(i,1)); %#ok<AGROW>
end
if numel(c)~=2
    fail('Arguments', ['Exactly two characteristics are required, %d given (a quantile is one characteristic, ' ...
                       'an interval is two).'], numel(c))
end
if size(q, 1)==2 && (q(1,1)==q(2,1) || q(1,2)>=q(2,2))
    fail('Arguments', 'The quantiles must increase with their probabilities.')
end

% Values.
for i = 1:2
    x = c(i).value;
    if c(i).type=='s'
        if x<=0
            fail('Arguments', 'The standard deviation must be positive.')
        elseif isinf(x) && ~any(strcmp(name, {'inv_gamma1', 'inv_gamma2'}))
            fail('Arguments', 'The standard deviation must be finite.')
        end
    elseif ~(lb<x && x<ub)
        labels = struct('m', 'mean', 'o', 'mode', 'q', 'quantile');
        fail('NoSolution', 'The %s (%g) must be strictly inside the support of the distribution, (%g, %g).', labels.(c(i).type), x, lb, ub)
    end
end
end


function check_location(name, c, lb, ub)
% The mean, the mode and the median of a symmetric distribution are equal, whatever the
% standard deviation. Two of them do not determine it if they are (almost) equal: the
% solution would only depend on rounding errors.
if ~any(strcmp(name, {'normal', 'beta', 'uniform'}))
    return
end
for i = 1:2
    if ~(any(c(i).type=='mo') || (c(i).type=='q' && abs(c(i).p-.5)<1e-12))
        return
    end
end
x = [c.value];
if isfinite(ub-lb)
    scale = ub-lb;
else
    scale = min(abs(x(1)-lb), abs(ub-x(1)));
    if isinf(scale), scale = max(abs(x)); end
end
if abs(x(1)-x(2))<=1e-9*scale
    fail('Undetermined', ['The mean, the mode and the median are almost equal: they do not determine the standard deviation. ' ...
                          'Give the standard deviation or another quantile.'])
end
end


function fail(id, varargin)
error(['prior_specification:' id], varargin{:})
end


function no_solution(name)
fail('NoSolution', 'No %s distribution has these two characteristics.', name)
end


% --- Families with a scale parameter -------------------------------------------

function [h, several] = scale_family(name, c, lb)
% The ratio of two characteristics (measured from the lower bound) only depends on the
% shape parameter.
several = false;
power = 1+strcmp(name, 'inv_gamma1'); % The scale is the square root of s for type 1.
for i = 1:2
    if c(i).type~='s'
        c(i).value = c(i).value-lb;
    end
end
x = [c.value];
t = [c.type];
if any(isinf(x))
    % Infinite standard deviation: same convention as Dynare.
    shape = 2*(3-power);
    k = find(isfinite(x));
    h = [shape, (x(k)/unit(name, shape, c(k)))^power];
    return
end
switch [name ' ' t]
  case 'gamma ms'
    h = [(x(1)/x(2))^2, x(2)^2/x(1)];
    return
  case 'gamma so'
    r = 4*(x(1)/x(2))^2;
    d = r/(sqrt(1+r)+1);
    h = [1+2/d, x(2)*d/2];
    return
  case 'inv_gamma2 ms'
    r = (x(1)/x(2))^2;
    h = [2*(2+r), 2*x(1)*(1+r)];
    return
  case 'weibull qq'
    l = -log1p(-[c.p]);
    shape = log(l(2)/l(1))/log(x(2)/x(1));
    h = [shape, x(1)/l(1)^(1/shape)];
    return
  case 'inv_gamma2 so'
    k = 2*(x(2)/x(1))^2;
    nu = roots([1, -(8+k), 20-4*k, -16-4*k]);
    nu = max(real(nu(abs(imag(nu))<=1e-12*abs(nu)))); % The only root greater than 4.
    h = [nu, x(2)*(nu+2)];
    return
  case {'gamma mo', 'inv_gamma2 mo', 'inv_gamma1 mo'}
    if x(2)>=x(1)
        fail('NoSolution', 'The mode of a %s distribution must be smaller than its mean.', name)
    end
    if strcmp(name, 'gamma')
        h = [x(1)/(x(1)-x(2)), x(1)-x(2)];
        return
    elseif strcmp(name, 'inv_gamma2')
        h = [2*(x(1)+x(2)), 4*x(1)*x(2)]/(x(1)-x(2));
        return
    end
end
% Lower bound of the shape parameter, so that the characteristics exist.
low = 0;
switch name
  case {'gamma', 'weibull'}
    low = double(any(t=='o'));
  case 'inv_gamma1'
    low = max([0, 1*any(t=='m'), 2*any(t=='s')]);
  case 'inv_gamma2'
    low = max([0, 2*any(t=='m'), 4*any(t=='s')]);
end
r = log(x(2)/x(1));
f = @(z) log(unit(name, low+exp(z), c(2))/unit(name, low+exp(z), c(1)))-r;
% When the distribution concentrates, the ratio of two locations tends to 1, and the ratio
% of the standard deviation to a location tends to 0.
if t(1)=='s'
    limit = 1;
elseif t(2)=='s'
    limit = -1;
elseif r==0 && t(2)=='q'
    limit = c(2).p-.5;
else
    limit = -r;
end
% From large to small shapes: the first solution is the least dispersed one.
last = log(1e-3);
if low>0
    last = -10;
end
[z, several] = first_root(f, linspace(log(1e5), last, 80), name, limit);
shape = low+exp(z);
h = [shape, (x(1)/unit(name, shape, c(1)))^power];
end


function u = unit(name, a, c)
% Characteristic c of the distribution with shape parameter a and unit scale.
switch name
  case 'gamma'
    switch c.type
      case 'm', u = a;
      case 's', u = sqrt(a);
      case 'o', u = a-1;
      case 'q', u = gammaincinv(c.p, a);
    end
  case 'inv_gamma1'
    switch c.type
      case 'm', u = exp(gammaln((a-1)/2)-gammaln(a/2))/sqrt(2);
      case 's', u = sqrt(max(1/(a-2)-exp(2*(gammaln((a-1)/2)-gammaln(a/2)))/2, 0));
      case 'o', u = 1/sqrt(a+1);
      case 'q', u = 1/sqrt(2*gammaincinv(c.p, a/2, 'upper'));
    end
  case 'inv_gamma2'
    switch c.type
      case 'm', u = 1/(a-2);
      case 's', u = sqrt(2/(a-4))/(a-2);
      case 'o', u = 1/(a+2);
      case 'q', u = 1/(2*gammaincinv(c.p, a/2, 'upper'));
    end
  case 'weibull'
    switch c.type
      case 'm', u = gamma(1+1/a);
      case 's', u = gamma(1+1/a)*sqrt(max(expm1(gammaln(1+2/a)-2*gammaln(1+1/a)), 0));
      case 'o', u = ((a-1)/a)^(1/a);
      case 'q', u = (-log1p(-c.p))^(1/a);
    end
end
end


% --- Beta distribution -----------------------------------------------------------

function [h, several] = beta_family(c, lb, ub)
% On [0, 1]. One of the characteristics is satisfied along a curve in the space of the
% hyperparameters, on which we look for the other one.
several = false;
limit = 0;
w = ub-lb;
for i = 1:2
    c(i).value = (c(i).value-lb*(c(i).type~='s'))/w;
end
x = [c.value];
switch [c.type]
  case 'ms'
    k = x(1)*(1-x(1))/x(2)^2-1;
    if k<=0
        fail('NoSolution', 'The standard deviation is too large: with this mean, it must be smaller than %g.', w*sqrt(x(1)*(1-x(1))))
    end
    h = [x(1), 1-x(1)]*k;
    return
  case 'mo'
    k = (2*x(1)-1)/(x(2)-x(1));
    if ~(isfinite(k) && k>0)
        fail('NoSolution', 'The mean of a beta distribution must be strictly between the middle of the support and the mode.')
    end
    h = [1+x(2)*k, 1+(1-x(2))*k];
    return
  case 'so'
    if x(1)>=1/sqrt(12)
        fail('NoSolution', 'With an interior mode, the standard deviation must be smaller than %g.', w/sqrt(12))
    end
    curve = @(z) 1+[x(2), 1-x(2)]*exp(z);
    f = @(z) log(beta_std(curve(z))/x(1));
    limit = -1;
    grid = linspace(35, -35, 70);
  case 'mq'
    curve = @(z) [x(1), 1-x(1)]*exp(z);
    f = @(z) betainc(x(2), x(1)*exp(z), (1-x(1))*exp(z))-c(2).p;
    grid = linspace(13, -9, 80);
    limit = concentrated_cdf(x)-c(2).p;
  case 'oq'
    curve = @(z) 1+[x(1), 1-x(1)]*exp(z);
    f = @(z) betainc(x(2), 1+x(1)*exp(z), 1+(1-x(1))*exp(z))-c(2).p;
    grid = linspace(13, -9, 80);
    limit = concentrated_cdf(x)-c(2).p;
  case 'sq'
    if x(1)>=.5
        fail('NoSolution', 'The standard deviation must be smaller than %g.', w/2)
    end
    r = sqrt(1-4*x(1)^2)/2;
    curve = @(z) beta_from_std(.5+sign(z)*r*(-expm1(-abs(z))), x(1));
    f = @(z) beta_cdf(x(2), curve(z))-c(2).p;
    grid = linspace(-12, 12, 120);
  case 'qq'
    curve = @(z) beta_from_quantile(x(1), c(1).p, exp(z));
    f = @(z) beta_cdf(x(2), curve(z))-c(2).p;
    grid = linspace(13, -9, 60);
    limit = 1;
end
[z, several] = first_root(f, grid, 'beta', limit);
h = curve(z);
end


function p = concentrated_cdf(x)
% Limit of P(X<=x(2)) when the distribution concentrates in x(1).
p = (1+sign(x(2)-x(1)))/2;
end


function p = beta_cdf(x, h)
p = betainc(x, h(1), h(2));
end


function s = beta_std(h)
s = sqrt(h(1)*h(2)/(h(1)+h(2)+1))/(h(1)+h(2));
end


function h = beta_from_std(m, s)
h = [m, 1-m]*(m*(1-m)/s^2-1);
end


function h = beta_from_quantile(q, p, k)
% Beta distribution such that alpha+beta=k and P(X<=q)=p.
f = @(z) betainc(q, k/(1+exp(-z)), k/(1+exp(z)))-p;
z = fzero(f, bracket(f, log(q/(1-q)), 1));
h = k./(1+exp([-z, z]));
end


% --- Normal distribution, possibly truncated ----------------------------------------

function [h, several] = normal_family(c, a, b)
several = false;
x = [c.value];
t = [c.type];
if isinf(a) && isinf(b)
    if strcmp(t, 'mo')
        fail('NoSolution', 'The mean and the mode of a normal distribution are equal: another characteristic is required.')
    end
    z = -sqrt(2)*erfcinv(2*[c.p]);
    switch t
      case 'ms', h = x;
      case 'so', h = x([2, 1]);
      case 'sq', h = [x(2)-z(2)*x(1), x(1)];
      case 'qq'
        s = (x(2)-x(1))/(z(2)-z(1));
        h = [x(1)-z(1)*s, s];
      otherwise % The mean, or the mode, and a quantile.
        h = [x(1), (x(2)-x(1))/z(2)];
        if c(2).p==.5 || h(2)<=0
            no_solution('normal')
        end
    end
    return
end
% Along the curve on which one of the characteristics (k) is satisfied, parameterized
% by the logarithm of sigma, we look for the other one (l).
switch t
  case {'mo', 'so'}, k = 2; l = 1;
  case 'sq',         k = 2; l = 1;
  otherwise,         k = 1; l = 2;
end
if t(k)=='o'
    location = @(s) x(k);
elseif t(k)=='m'
    location = @(s) solve_location(@(mu) x(k)-truncated_mean(mu, s, a, b), x(k), s);
else
    location = @(s) solve_location(@(mu) truncated_cdf(x(k), mu, s, a, b)-c(k).p, x(k), s);
end
switch t(l)
  case 'm', f = @(z) truncated_mean(location(exp(z)), exp(z), a, b)-x(l);
  case 's', f = @(z) log(truncated_std(location(exp(z)), exp(z), a, b)/x(l));
  case 'q', f = @(z) truncated_cdf(x(l), location(exp(z)), exp(z), a, b)-c(l).p;
end
if isfinite(b-a)
    scale = [1e-4, 1]*(b-a);
else
    if isfinite(a), d = abs(x-a); else, d = abs(x-b); end
    d(t=='s') = x(t=='s');
    scale = [1e-4*min(d), max(d)];
end
% The grid starts with a distribution more concentrated than the one we look for.
if any(t=='s')
    scale(1) = min(scale(1), x(t=='s')/2);
elseif t(2)=='q' && x(1)~=x(2)
    scale(1) = min(scale(1), abs(x(2)-x(1))/20);
end
grid = log([scale(1), 1e3*scale(2)]);
grid = linspace(grid(1), grid(2), ceil(diff(grid)/.25)+1);
[z, several] = first_root(f, grid, 'truncated normal', 0);
h = [location(exp(z)), exp(z)];
end


function mu = solve_location(f, start, s)
mu = fzero(f, bracket(f, start, s));
end


function [y, w, c] = truncated_nodes(mu, s, a, b)
% Nodes (measured from the mode, c) and weights to integrate the density of the
% truncated distribution, on the interval where it is not negligible.
[x, omega] = gauss_legendre();
c = min(max(mu, a), b);
d = abs(c-mu);
range = 80*s^2/(d+sqrt(d^2+80*s^2));
y1 = max(a-c, -range);
y2 = min(b-c, range);
y = (y1+y2)/2+(y2-y1)/2*x;
w = (y2-y1)/2*omega.*exp(-y.*(y+2*(c-mu))/(2*s^2));
end


function m = truncated_mean(mu, s, a, b)
[y, w, c] = truncated_nodes(mu, s, a, b);
m = c+sum(w.*y)/sum(w);
end


function s = truncated_std(mu, s, a, b)
[y, w] = truncated_nodes(mu, s, a, b);
w = w/sum(w);
s = sqrt(sum(w.*(y-sum(w.*y)).^2));
end


function p = truncated_cdf(x, mu, s, a, b)
[~, w1, c1] = truncated_nodes(mu, s, a, x);
[~, w2, c2] = truncated_nodes(mu, s, x, b);
% The densities are relative to their values at c1 and c2.
r = exp(((c1-mu)^2-(c2-mu)^2)/(2*s^2));
if isinf(r)
    p = 0;
else
    p = sum(w1)/(sum(w1)+r*sum(w2));
end
end


function [x, w] = gauss_legendre()
persistent nodes weights
if isempty(nodes)
    n = 80;
    k = 1:n-1;
    d = k./sqrt(4*k.^2-1);
    [v, e] = eig(diag(d, 1)+diag(d, -1));
    nodes = diag(e);
    weights = 2*v(1,:)'.^2;
end
x = nodes;
w = weights;
end


% --- Uniform distribution --------------------------------------------------------------

function h = uniform_family(c)
x = [c.value];
switch [c.type]
  case 'ms'
    h = x(1)+[-1, 1]*sqrt(3)*x(2);
  case 'sq'
    w = sqrt(12)*x(1);
    h = x(2)+[-c(2).p, 1-c(2).p]*w;
  case 'qq'
    w = (x(2)-x(1))/(c(2).p-c(1).p);
    h = x(1)+[-c(1).p, 1-c(1).p]*w;
  case 'mq'
    w = (x(2)-x(1))/(c(2).p-.5);
    if c(2).p==.5 || w<=0
        no_solution('uniform')
    end
    h = x(1)+[-w, w]/2;
  otherwise
    fail('NoSolution', 'Every point of the support of a uniform distribution is a mode: another characteristic is required.')
end
end


% --- Equations -------------------------------------------------------------------------

function [x, several] = first_root(f, grid, name, limit)
% First zero of f along the grid. several is true if there are others. The grid starts with
% the most concentrated distributions, and limit has the sign of f when the distribution
% concentrates further (0 if unknown): if f does not have this sign at the beginning of the
% grid, there is a solution before it.
if limit*evaluate(f, grid(1))<0
    fail('TooConcentrated', ['A %s distribution has these two characteristics, but it is too concentrated to be computed: ' ...
                             'the two values are almost equal, or the standard deviation is almost zero.'], name)
end
y = NaN(size(grid));
for i = 1:numel(grid)
    y(i) = evaluate(f, grid(i));
end
valid = isfinite(y);
grid = grid(valid);
y = y(valid);
% Two zeros may be hidden between two points, around a local minimum of |f|.
for i = 2:numel(y)-1
    if y(i-1)*y(i)>0 && y(i)*y(i+1)>0 && abs(y(i))<=min(abs(y(i-1)), abs(y(i+1)))
        e = sign(y(i));
        z = fminbnd(@(z) finite(e*evaluate(f, z)), min(grid(i-1), grid(i+1)), max(grid(i-1), grid(i+1)), optimset('TolX', 1e-10));
        v = evaluate(f, z);
        if e*v<0
            grid(end+1) = z; %#ok<AGROW>
            y(end+1) = v; %#ok<AGROW>
        end
    end
end
if numel(grid)>1 && grid(1)>grid(2)
    [grid, i] = sort(grid, 'descend');
else
    [grid, i] = sort(grid);
end
y = y(i);
i = find(diff(y>0));
if isempty(i)
    no_solution(name)
end
several = numel(i)>1;
x = fzero(f, grid([i(1), i(1)+1]), optimset('TolX', 1e-14));
end


function y = evaluate(f, x)
% NaN if f cannot be evaluated.
try
    y = f(x);
    if ~isreal(y), y = NaN; end
catch
    y = NaN;
end
end


function y = finite(y)
if isnan(y), y = realmax; end
end


function x = bracket(f, x, step)
% Interval on which f, a decreasing function, changes sign.
x = [x-step, x+step];
for i = 1:60
    if f(x(1))>0, break, end
    x(1) = x(1)-step*2^i;
end
for i = 1:60
    if f(x(2))<0, break, end
    x(2) = x(2)+step*2^i;
end
end


% --- Results -----------------------------------------------------------------------------

function info = describe(name, h, lb, ub)
info = struct('distribution', name, 'hyperparameters', h, 'mean', NaN, 'std', NaN, 'mode', NaN, 'support', [lb, ub]);
switch name
  case {'gamma', 'weibull', 'inv_gamma1', 'inv_gamma2'}
    scale = h(2);
    exists = [true, true];
    if strcmp(name, 'inv_gamma1')
        scale = sqrt(scale);
        exists = h(1)>[1, 2];
    elseif strcmp(name, 'inv_gamma2')
        exists = h(1)>[2, 4];
    end
    info.mean = Inf;
    info.std = Inf;
    if exists(1), info.mean = lb+scale*unit(name, h(1), struct('type', 'm')); end
    if exists(2), info.std = scale*unit(name, h(1), struct('type', 's')); end
    info.mode = lb;
    if h(1)>1 || strncmp(name, 'inv', 3)
        info.mode = lb+scale*unit(name, h(1), struct('type', 'o'));
    end
  case 'beta'
    info.mean = lb+(ub-lb)*h(1)/sum(h);
    info.std = (ub-lb)*beta_std(h);
    if all(h>1)
        info.mode = lb+(ub-lb)*(h(1)-1)/(sum(h)-2);
    elseif all(h<1)
        info.mode = [lb, ub];
    elseif any(h~=1)
        if h(1)<h(2), info.mode = lb; else, info.mode = ub; end
    end
  case 'normal'
    info.mean = h(1);
    info.std = h(2);
    if isfinite(lb) || isfinite(ub)
        info.mean = truncated_mean(h(1), h(2), lb, ub);
        info.std = truncated_std(h(1), h(2), lb, ub);
    end
    info.mode = min(max(h(1), lb), ub);
  case 'uniform'
    info.mean = sum(h)/2;
    info.std = (h(2)-h(1))/sqrt(12);
end
end


function display_summary(name, c, lb, ub, m, s, info)
fprintf('\n  %s distribution on [%g, %g]\n\n', name, lb, ub)
fprintf('    mean  %g\n    std   %g\n', info.mean, info.std)
if ~any(isnan(info.mode))
    fprintf('    mode  %s\n', strtrim(sprintf('%g  ', info.mode)))
end
for i = 1:2
    if c(i).type=='q'
        fprintf('    P(X <= %g) = %g\n', c(i).value, c(i).p)
    end
end
bounds = '';
if strcmp(name, 'normal') && (isfinite(lb) || isfinite(ub)) || (strcmp(name, 'beta') && (lb~=0 || ub~=1))
    bounds = sprintf(', %g, %g', lb, ub);
elseif ~any(strcmp(name, {'normal', 'beta', 'uniform'})) && lb~=0
    bounds = sprintf(', %g', lb);
end
if isfinite(s) || any([c.type]=='s')
    fprintf('\n  In the estimated_params block:\n\n    PARAMETER, %s_pdf, %.6g, %.6g%s;\n\n', name, m, s, bounds)
else
    fprintf('\n')
end
end
