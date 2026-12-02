function val = phi(t,z)
    z = z(:);
    t = t(:).';

    val = zeros(numel(z), numel(t));

    for ii = 1:numel(t)
        k = t(ii);

        if k == 0
            val(:,ii) = exp(-z);
        else
            j = 0:k-1;
            val(:,ii) = ...
                (exp(-z) - sum((-z).^j ./ factorial(j), 2)) ...
                ./ (-z).^k;
        end
    end
end