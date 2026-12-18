function o = ObjectiveFunction(x)
% Write your objective function here. x is a row vector with dim values; return the value to minimise.
% To maximise g(x), return -g(x). For constraints, see Get_Engineering_details.m in "CNO for engineering problems".
o = sum(x.^2);
end
