function p = bounded_normal_pdf(x, mu, sd, lb, ub)
    if x < lb || x > ub
        p = 0;
    else
        p = normpdf(x, mu, sd);
    end
end