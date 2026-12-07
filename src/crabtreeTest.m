function [on, mu, et, cls] = crabtreeTest(m, gref, opts, mu0, margin, etohMin)
% crabtreeTest  Overflow onset, mu_max, ethanol at mu_max and class of a model
% in the glucose chemostat (build/step3_calibrate_pool_bounds.m, Sim 7).
%
%   [on, mu, et, cls] = crabtreeTest(m, gref, opts, mu0, margin, etohMin)
%
% m        model with the medium (glucoseChemostatModel)
% gref     reference with unlimited protein (fully respiratory minimum)
% mu0      mu_max of the same model without pool bounds (for 'growth-limited')
% margin   relative margin of the classes (e.g. 0.05)
% etohMin  ethanol secretion [mmol gDW^-1 h^-1] that counts as Crabtree
%
% on   overflow onset (overflowOnset; NaN = none before mu_max)
% mu   mu_max
% et   ethanol at D = 0.999 mu_max (ethanolAtGrowth, Sim 1 protocol)
% cls  'Crabtree'            onset D_on > 0, mu_max > (1 + margin) D_on, et > etohMin
%      'by-product overflow' as 'Crabtree' but et <= etohMin (other by-products)
%      'overflow at 0'       overflow already at D = 0
%      'growth-limited'      growth stops at (or right after) the onset, or no
%                            overflow and mu_max < (1 - margin) mu0
%      'no effect'           none of these
%      'no growth'

    [on, mu] = overflowOnset(m, gref, opts);
    et = NaN;
    if mu > 0, et = ethanolAtGrowth(m, 0.999 * mu, opts); end

    if ~(mu > 0)
        cls = 'no growth';
    elseif ~isnan(on)
        if on <= 0
            cls = 'overflow at 0';
        elseif mu > (1 + margin) * on && et > etohMin
            cls = 'Crabtree';
        elseif mu > (1 + margin) * on
            cls = 'by-product overflow';
        else
            cls = 'growth-limited';
        end
    elseif mu < (1 - margin) * mu0
        cls = 'growth-limited';
    else
        cls = 'no effect';
    end
end
