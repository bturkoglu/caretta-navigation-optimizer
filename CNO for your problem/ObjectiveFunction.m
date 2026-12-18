function o = ObjectiveFunction(x)
% Change this function to your objective function. x is a row vector with one value per variable; return one
% number, the value to minimise. To maximise g(x), return -g(x). For constraints, add a penalty to the value,
% as in the files of the folder "CNO for engineering problems".
o = sum(x.^2);
end
