%% sets the LP feasibility and optimality tolerances given in options.solverTolerance
% The output must be stored in a variable by the caller: the previous values are restored when
% that variable is cleared, which happens when the calling function ends (or when an error occurs).
function restoreHandle = applySolverTolerance(options)

restoreHandle = [];
if ~isfield(options,'solverTolerance') || isempty(options.solverTolerance), return; end
oldFeasTol = getCobraSolverParams('LP','feasTol');
oldOptTol = getCobraSolverParams('LP','optTol');
changeCobraSolverParams('LP','feasTol',options.solverTolerance);
changeCobraSolverParams('LP','optTol',options.solverTolerance);
restoreHandle = onCleanup(@() restoreSolverTolerance(oldFeasTol, oldOptTol));
end

function restoreSolverTolerance(feasTol, optTol)
changeCobraSolverParams('LP','feasTol',feasTol);
changeCobraSolverParams('LP','optTol',optTol);
end
