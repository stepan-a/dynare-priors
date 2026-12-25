% Compare prior_specification.m aux résultats de priors.py (cas.py).
addpath(fullfile(pwd, '..', 'web'))
warning('off', 'all')
D = csvread(fullfile('..', 'build', 'cas.csv'));
if exist('OCTAVE_VERSION', 'builtin')
    % Octave est plus lent : un cas sur huit, dont le quart numéro PART.
    D = D(1:8:end,:);
    part = str2double(getenv('PART'));
    if ~isnan(part), D = D(part:4:end,:); end
end
names = {'gamma', 'inv_gamma1', 'inv_gamma2', 'weibull', 'beta', 'normal', 'uniform'};
moments = {'mean', 'std', 'mode'};
status = {'NoSolution', 'TooConcentrated', 'Undetermined'};
bad = 0;
worst = zeros(1, 7);
for i = 1:size(D, 1)
    d = D(i,:);
    args = {'distribution', names{d(1)}};
    q = [];
    for j = [2 5]
        if d(j)<4
            args = [args, {moments{d(j)}, d(j+1)}];
        else
            q = [q; d(j+2), d(j+1)];
        end
    end
    if ~isempty(q), args = [args, {'quantile', q}]; end
    if d(1)<7, args = [args, {'lower_bound', d(8)}]; end
    if d(1)==5 || d(1)==6, args = [args, {'upper_bound', d(9)}]; end
    s = 0;
    e = 0;
    try
        [~, ~, info] = prior_specification(args{:});
        if d(13)==0
            e = max(abs(info.hyperparameters-d(10:11))./max(1e-3, abs(d(10:11))));
            worst(d(1)) = max(worst(d(1)), e);
        end
    catch err
        s = 1;
        k = find(strcmp(strrep(err.identifier, 'prior_specification:', ''), status));
        if ~isempty(k), s = k; end
    end
    if s~=d(13) || e>1e-3
        bad = bad+1;
        if bad<=10
            fprintf('%s : python %d, matlab %d, erreur %.1e : %s\n', names{d(1)}, d(13), s, e, sprintf('%.9g ', d(2:12)))
        end
    end
end
for l = 1:7
    fprintf('%-11s erreur relative maximale %.1e\n', names{l}, worst(l))
end
fprintf('%d cas, %d differences\n', size(D, 1), bad)
if bad || ~size(D, 1), exit(1), end
