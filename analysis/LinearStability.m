classdef LinearStability < FEAnalysis

    properties
        lambdas, qforms, freedofs, fixeddofs;
    end

   methods
       function obj = LinearStability(felems, mesh)
            obj= obj@FEAnalysis( felems, mesh );
            obj.rotations=[];
       end
       
       function solve(obj, num_eigenvalues)
           [I,J,~,~] = obj.globalMatrixIndices();
           obj.prepareRHSVectors();
           if size(obj.rotations,1)== 0 
               solver = LinearEquationsSystem(I, J, obj.toFEMVector(obj.supports));
           else
               solver = LinearEquationsSystemTr2D(I, J, obj.toFEMVector(obj.supports),obj.rotations);
               R=0;
           end
           obj.freedofs=solver.freedofs;
           obj.fixeddofs=solver.supdofs;
           K = obj.globalMatrixAggregationWeighted('computeStifnessMatrix', 1);
           obj.qfem = solver.solve(K, obj.Pfem );
           obj.qnodal = obj.fromFEMVector( obj.qfem );
           obj.computeElementResults(1);
           Kg = obj.globalMatrixAggregationWeighted('computeGeometricStifnessMatrix', 1);
           [obj.qforms, obj.lambdas]=solver.solveEigenproblem(K,Kg,num_eigenvalues);
       end

       function solveWeighted (obj, x, num_eigenvalues )
           [I,J,~,~] = obj.globalMatrixIndices();
           obj.prepareRHSVectors();
           if size(obj.rotations,1)== 0 
               solver = LinearEquationsSystem(I, J, obj.toFEMVector(obj.supports));
           else
               solver = LinearEquationsSystemTr2D(I, J, obj.toFEMVector(obj.supports),obj.rotations);
               R=0;
           end
           obj.freedofs=solver.freedofs;
           K = obj.globalMatrixAggregationWeighted('computeStifnessMatrix',x);
           obj.qfem = solver.solve(K, obj.Pfem );
           obj.qnodal = obj.fromFEMVector( obj.qfem );
           obj.computeElementResults(x);
           Kg = obj.globalMatrixAggregationWeighted('computeGeometricStifnessMatrix',x);
           [obj.qforms,obj.lambdas]=solver.solveEigenproblem(K,Kg,num_eigenvalues);
       end

       function setForm(obj,i)
           obj.qfem = 0*obj.Pfem;
           obj.qfem = obj.qforms(:,i);
           obj.qnodal = obj.fromFEMVector( obj.qfem );
           obj.computeElementResults(1);
       end
   end
end
