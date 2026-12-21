function [model] = alterbounds(model)
%to change bounds of model
for i = 1:length(model.lb)
    if model.lb(i) == -999999
        model.lb(i) = -1000;
    elseif model.lb(i) == 999999
        model.lb(i) == 1000;
    end
    if model.ub(i) == 999999
        model.ub(i) = 1000;
    elseif model.ub(i) == -999999
        model.ub(i) == -1000;
    end
end
end
