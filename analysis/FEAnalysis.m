classdef (Abstract) FEAnalysis < handle
    
    properties
        felems, mesh, ndofs, supports, rotations, Pnodal, qnodal, Pfem, qfem;
        selTolerance;
        matrixIndexCache;
    end
  
    methods
        function obj = FEAnalysis(felems, mesh)
            if iscell(felems)
                % Canonical orientation: a column. Call sites write the cell
                % array both ways ({fe1 fe2} and {fe1; fe2}), and the accessors
                % below index it as a column, so normalise here rather than
                % making every accessor orientation-proof.
                obj.felems = felems(:);
            else
                obj.felems = { felems };
            end
            obj.mesh = mesh;
            obj.ndofs = obj.felems{1}.eDofs;
            % Preserve element-declared DOF ordering when combining analyses.
            for k = 2:numel(obj.felems)
                [tf,~] = ismember(obj.felems{k}.eDofs, obj.ndofs);
                obj.ndofs = [obj.ndofs obj.felems{k}.eDofs(~tf)];
            end
            obj.selTolerance=1.0E-05;
            obj.Pnodal = zeros( size(mesh.nodes,1), size(obj.ndofs,2) );
            obj.Pfem = []; %zeros( size(mesh.nodes,1) * size(obj.ndofs,2), 1 );
            obj.qnodal = zeros( size(mesh.nodes,1), size(obj.ndofs,2) );
            obj.supports = zeros( size(mesh.nodes,1), size(obj.ndofs,2) );
            obj.matrixIndexCache = [];
        end
        function dim = getTaskDim(obj)
            dim = size(obj.mesh.nodes,1)*size(obj.ndofs,2);
        end
        function ne = getTotalElemsNumber(obj)
            ne=0;
            for k=1:numel(obj.felems)
                ne = ne + size( obj.felems{k}.elems, 1);
            end
        end
        function ei = getElemIndices(obj)
             ne=numel(obj.felems);
             ei=cell(ne,1);
             offset=1;
             for k=1:ne  
                 ei{k}=offset:offset+size(obj.felems{k}.elems,1)-1;
                 offset=offset+size(obj.felems{k}.elems,1);
             end
        end
        function selems = selectElems(obj,selector)
             ne=numel(obj.felems);
             tne=obj.getTotalElemsNumber();
             selems=[];
             for k=1:ne  
                 selems = find( ...
                            selector.select( ...
                                permute( ...
                                    mean( ...
                                        reshape( ...
                                            obj.mesh.nodes( ...
                                                obj.felems{k}.elems', ...
                                                : ...
                                                ), ...
                                            size(obj.felems{k}.elems,2), ...
                                            size(obj.felems{k}.elems,1), ...
                                            size(obj.mesh.nodes,2) ...
                                         ) ...
                                     ), ...
                                     [3,2,1])' ...
                                 ) ...
                               );
             end
        end
        function setRotations(obj, r)
           obj.rotations=r;
        end
        function setNodalSupportRotations(obj, selector, angle)
           if size(obj.rotations,1) == 0
               obj.rotations=zeros(size(obj.mesh.nodes,1),1);
           end
           inodes=find(selector.select(obj.mesh.nodes));
           obj.rotations(inodes)=angle;
        end
        function Fe = toFEMVector( obj, F )
                Fe = reshape(F',obj.getTaskDim(),1);
        end
        function F = fromFEMVector( obj, Fe )
            F=reshape(Fe,size(obj.ndofs,2),size(Fe,1)/size(obj.ndofs,2))';
        end
        function K = assemblyGlobalMatrix(obj, fname, x, is_const)
            % DEPRECATED transitional wrapper -- D1, removed in Phase 6.
            %
            % Vibrations' eight call sites keep working across the D6 API
            % change. The delegation is not a straight rename: this branch
            % multiplied the density in the assembler and guarded it on
            % numel(x)==ne, which silently skips the weighting whenever x is
            % the global density vector and ne is one group's element count.
            % globalMatrixAggregationWeighted slices x(ei{k}) per group
            % instead, which is correct by construction for several groups.
            %
            % Only the stiffness has a one-element variant for uniform meshes.
            % Mass and geometric matrices go through the general routine.
            if is_const && strcmp(fname, 'computeStifnessMatrix')
                fname = 'computeStifnessMatrixConst';
            end
            K = obj.globalMatrixAggregationWeighted(fname, x);
        end
        function K = globalMatrixAggregation(obj, fname)
            parts = cell(numel(obj.felems), 1);
            for k=1:numel(obj.felems)
                if ismethod(obj.felems{k},fname)
                    parts{k} = obj.felems{k}.(fname)(obj.mesh.nodes);
                else
                    error("Class " + class(obj.felems{k}) + " or its predecessors not implements function :" + fname);
                end
            end
            K = vertcat(parts{:});
        end
        function K = globalMatrixAggregationWeighted(obj, fname, x)
            parts = cell(numel(obj.felems), 1);
            ei = obj.getElemIndices();
            if numel(x) == 1
                x = ones(obj.getTotalElemsNumber(), 1);
            end
            for k = 1:numel(obj.felems)
                if ismethod(obj.felems{k}, fname)
                    parts{k} = obj.felems{k}.(fname)(obj.mesh.nodes, x(ei{k}));
                else
                    error("Class " + class(obj.felems{k}) + " or its predecessors not implements function :" + fname);
                end
            end
            K = vertcat(parts{:});
        end
        function K = assemblyNonlinearGlobalMatix(obj, fname, q )
            K = [];
            for k=1:numel(obj.felems)
                if ismethod(obj.felems{k},fname)
                    K = [ K obj.felems{k}.(fname)(obj.mesh.nodes, obj.qnodal ) ];
                else
                    error("Class " + class(obj.felems{k}) + " or its predecessors not implements function :"+fname);
                end
            end
        end
        function [I,J,V,Ksize] = globalMatrixIndices(obj)
            if ~isempty(obj.matrixIndexCache)
                I = obj.matrixIndexCache.I;
                J = obj.matrixIndexCache.J;
                V = obj.matrixIndexCache.V;
                Ksize = obj.matrixIndexCache.Ksize;
                return
            end
            I=[];
            J=[];
            V=[];
            Ksize = 0;
            for k=1:numel(obj.felems)
                [Ie,Je,Ve,Kesize] = obj.felems{k}.sparseMatrixAllocDataUniform( obj.ndofs );
                I = [ I; reshape(Ie',[],1) ];
                J = [ J; reshape(Je',[],1) ];
                V = [ V; reshape(Ve',[],1) ];
                Ksize = Ksize + Kesize;
            end
            obj.matrixIndexCache = struct('I', I, 'J', J, 'V', V, 'Ksize', Ksize);
        end
        function id = findDOFsIndices(obj,dofnames)
            % Resolve DOFs in the same order requested by the caller.
            [tf,id] = ismember(dofnames, obj.ndofs);
            assert(all(tf), 'Unknown DOF name');
        end
        
        function q = getSolution(obj,n)
            obj.qnodal = obj.fromFEMVector( obj.qfem(:,n) );
            q = obj.qnodal;
        end

        function clearCurrentLoad(obj)
                obj.Pnodal(:)=0;
                obj.Pfem=[];
        end
        function P = getCurrentNodalLoad(obj)
            P=obj.Pnodal;
        end
        function P = getCurrentFEMlLoad(obj)
            P=obj.Pfem;
        end
        function P = setCurrentNodalLoad(obj,P)
            obj.Pnodal=P;
        end
        function createNextRightHandSideVector(obj)
            obj.Pfem=[obj.Pfem obj.toFEMVector(obj.Pnodal) ];
            obj.Pnodal(:) = 0;
        end
        function setRightHandSideVectorAsCurrent(obj,n)
            obj.Pnodal = obj.fromFEMVector( obj.Pfem(:,n) );
        end
        
        function setCurrentLoadToRightHandSideVectors(obj,n)
            if size(obj.Pfem,2)==0  
                obj.Pfem = obj.toFEMVector( obj.Pnodal );
            else
                obj.Pfem(:,n) =  obj.Pfem(:,n) + obj.toFEMVector( obj.Pnodal );
            end
        end

        function prepareRHSVectors(obj)
            obj.setCurrentLoadToRightHandSideVectors(size(obj.Pfem,2));
            obj.Pnodal(:)=0;
        end

        function loadClosestNode(obj, x, dofnames, values )
           obj.Pnodal( obj.mesh.findClosestNode(x), obj.findDOFsIndices( dofnames ) ) = obj.Pnodal( obj.mesh.findClosestNode(x), obj.findDOFsIndices( dofnames ) ) + values;
           %obj.Pnodal( obj.mesh.findClosestNode(x), obj.findDOFsIndices( dofnames ) ) =  values;
        end

        function loadNodes(obj, nodesel, dofnames, values )
           snodes = find( nodesel.select( obj.nodes) );
           obj.Pnodal( snodes, obj.findDOFsIndices( dofnames ) ) =  obj.Pnodal( snodes, obj.findDOFsIndices( dofnames ) ) + repmat(values, size(snodes,1),1 );
        end
        function loadNodesByNumbers(obj, nodes, dofnames, values )
            snodes=nodes';
           obj.Pnodal( snodes, obj.findDOFsIndices( dofnames ) ) =  obj.Pnodal( snodes, obj.findDOFsIndices( dofnames ) ) + repmat(values, size(snodes,1),1 );
        end
        function elementLoadLineIntegral(obj, mode, edgesSel, dofnames, valueFn )
            di = obj.findDOFsIndices(dofnames);
            for k=1:numel(obj.felems)
                fedges = obj.felems{k}.findEdges(obj.mesh.findNodes(edgesSel)); 
                Pelems = obj.felems{k}.loadLineIntegral(mode, obj.mesh.nodes, fedges, dofnames, di, obj.Pnodal, valueFn);
                obj.Pnodal = Pelems;
            end
        end
        function lnodes = elementLoadSurfaceIntegral(obj, mode, faceSel, dofnames, valueFn )
            di = obj.findDOFsIndices(dofnames);
            lnodes=[];
            for k=1:numel(obj.felems)
                lnd=obj.mesh.findNodes(faceSel);
                ffaces = obj.felems{k}.findFaces(lnd); 
                lnodes=[lnodes lnd];
                obj.Pnodal = obj.felems{k}.loadSurfaceIntegral(mode, obj.mesh.nodes, ffaces, dofnames, di, obj.Pnodal, valueFn);
            end
        end
        function loadElementsThermal(obj,elemSel,alpha)
            for k=1:numel(obj.felems)
                selems = obj.selectElems(elemSel);
                obj.Pnodal = obj.felems{k}.thermalLoad(obj.mesh.nodes, selems, obj.Pnodal, alpha);
            end
        end
        function loadElementsSelfWeight(obj,x, load_factor)
            for k=1:numel(obj.felems)
                obj.Pnodal = load_factor * obj.felems{k}.selfWeightLoad(obj.mesh.nodes, [], x, obj.Pnodal );
            end
        end
        function fixClosestNode(obj, x, dofnames, values )
           node = obj.mesh.findClosestNode(x);
           obj.qnodal(node, obj.findDOFsIndices( dofnames ) ) = values;
           obj.supports(node, obj.findDOFsIndices( dofnames ) ) = ones( 1, size( dofnames, 2) );
        end
        function fixNodes(obj, selector, dofnames, varargin )
           inds = obj.findDOFsIndices( dofnames );
           snodes = find(selector.select(obj.mesh.nodes));
           if  nargin==4
               obj.qnodal(snodes, inds) = repmat(varargin{1}, size(snodes,1),1 );
           end
           obj.supports(snodes, obj.findDOFsIndices( dofnames ) ) = ones( size(snodes,1), size(dofnames,2) );
        end
        function initializeResults(obj)
            cellfun(@(x) x.initializeResults(),obj.felems);
        end
        function computeElementResults(obj,varargin)
            resnumber=0;
            nnodes=size(obj.mesh.nodes, 1);
            ei = obj.getElemIndices();
            
            if ( nargin == 2 )
                x=varargin{1};
                if isscalar(x)
                    % Vibrations' callers pass one weight for every element
                    x = x * ones(1, max(cellfun(@(e) max([e(:); 0]), ei)));
                end
                for k=1:numel(obj.felems)
                    obj.felems{k}.computeResults( obj.mesh.nodes, obj.qnodal,x(ei{k}));
                end
            else
                cellfun(@(x) x.computeResults( obj.mesh.nodes,obj.qnodal ),obj.felems);
            end
            resnumber = max(cellfun( @(x) size(x.results.gp.all,1), obj.felems),1);
            nres = zeros( nnodes, resnumber(1) );
            ires = zeros( nnodes, resnumber(1) );
            for l=1:numel(obj.felems)
                el = obj.felems{l}.elems;
                sfv=obj.felems{l}.shapeFn.getRecoveryMatrix();
                nElemResults = size(obj.felems{l}.results.gp.all, 1);
                for k=1:size(el,1)
                  gpValues = reshape(obj.felems{l}.results.gp.all(:,k,:), nElemResults, []);
                  neres = sfv * gpValues.';
                  nres( el( k, : ), : ) = nres( el( k, : ), : ) + neres;
                  ires( el( k, : ), : ) = ires( el( k, : ), : ) + 1;
                end
            end
            for l=1:numel(obj.felems)
              obj.felems{l}.results.nodal.all = nres ./ ires;
            end
        end
        function printProblemInfo(obj)
            disp('');
            disp(' *** Matlab Object Oriented Finite Element Method *** ');
            disp(' *** P. Tauzowski (C) 2021 ************************* ');
            disp("Problem type                    :"+class(obj));
            disp("Number of nodes                 :"+num2str(size(obj.mesh.nodes,1)));
            disp("Number of degrees of freedom    :"+num2str(obj.getTaskDim()));
            disp("Number of element types         :"+num2str(numel(obj.felems)));
            ne=0;
            for k=1:numel(obj.felems)
                disp("     element "+class(obj.felems{k}));
                disp("     number of instances :"+num2str(size(obj.felems{k}.elems,1)));
                ne = ne + size(obj.felems{k}.elems,1);
            end
            disp("Total number of finite elements :"+num2str(ne));
            
        end
        function plotNodes(obj)
            hold on;
            daspect([1 1 1]);
            if  size( obj.mesh.nodes, 2) == 2 
                plot(obj.mesh.nodes(:,1), obj.mesh.nodes(:,2), 'o');
            elseif size( obj.mesh.nodes, 2) == 3
                 plot3(obj.mesh.nodes(:,1), obj.mesh.nodes(:,2), obj.mesh.nodes(:,3), 'o');
            end
                
        end
        function plotSelectedNodes(obj,sel)
            hold on;
            daspect([1 1 1]);
            sn = sel.select( obj.mesh.nodes );
            plot(obj.mesh.nodes(sn,1), obj.mesh.nodes(sn,2), 'o');
        end
        function plotFiniteElements(obj)
             for k=1:numel(obj.felems)
                 obj.felems{k}.plot(obj.mesh.nodes);
             end
        end
        function plotCurrentLoad(obj)
              dim    = size(obj.mesh.nodes,2);
              dg     = norm( max(obj.mesh.nodes) - min(obj.mesh.nodes) );
              maxs = max( abs(min(min(obj.Pnodal))), abs(max(max(obj.Pnodal)) ) );
              xp = obj.mesh.nodes - obj.Pnodal ./ maxs * dg * 0.05;

              if dim == 2
                X = [xp(:,1) obj.mesh.nodes(:,1)]';
                Y = [xp(:,2) obj.mesh.nodes(:,2)]';
                plot( X, Y, 'm', 'LineWidth', 4 );
             elseif dim == 3
                X = [xp(:,1) obj.mesh.nodes(:,1)]';
                Y = [xp(:,2) obj.mesh.nodes(:,2)]';
                Z = [xp(:,3) obj.mesh.nodes(:,3)]';
                plot3( X, Y, Z, 'm', 'LineWidth', 4 );
             end
        end
       
        function plotSupport(obj)
              dim    = size(obj.mesh.nodes,2);
              dg     = norm( max(obj.mesh.nodes) - min(obj.mesh.nodes) );
              xs =  obj.mesh.nodes;
              xps = xs;

              irots = find(obj.rotations);

              xp = xps - obj.supports * dg * 0.02;
              
              for k=1:length(irots(:))
                  alpha = obj.rotations(irots(k));
                  xp(irots(k),1) = xps(irots(k),1) - cos(alpha*pi/180) * dg * 0.02; 
                  xp(irots(k),2) = xps(irots(k),2) - sin(alpha*pi/180) * dg * 0.02; 
              end

             if dim == 2
                X = [xp(:,1) xs(:,1)]';
                Y = [xp(:,2) xs(:,2)]';
                plot( X, Y, 'b', 'LineWidth', 4 );
             elseif dim == 3
                X = [xp(:,1) xs(:,1)]';
                Y = [xp(:,2) xs(:,2)]';
                Z = [xp(:,3) xs(:,3)]';
                plot3( X, Y, Z, 'b', 'LineWidth', 4 );
             end
        end
        
        function plotMaps( obj, mapNames, scd )
            for mapName=mapNames(:)'
                figure, hold on, axis off;
                daspect([1 1 1]);
                dg     = norm( max(obj.mesh.nodes) - min(obj.mesh.nodes) );
                maxs = max( abs(min(min(obj.qfem))), abs(max(max(obj.qfem)) ) );
                for k=1:numel(obj.felems)
                   valueIndex = find(obj.felems{k}.results.names == mapName);
                   if size(valueIndex,2)==0
                        valueIndex = find(obj.felems{k}.eDofs == mapName);
                        if size(valueIndex,2)==0
                            error("Map name " + mapName + " not implemented in element:" + class(obj.felems{k}));
                        else
                            C = obj.qnodal(:,valueIndex);
                            title("displacement "+mapName);
                        end
                    else
                        C = obj.felems{k}.results.nodal.all(:,valueIndex);
                        title(obj.felems{k}.results.descriptions(valueIndex));
                    end
                   obj.felems{k}.plotMap( obj.mesh.nodes, obj.qnodal, C, dg / maxs * scd );
                end
            end
        end
        
        function plotAllNodeNumbers(obj)
            text(obj.nodes(:,1),obj.nodes(:,2),num2str(1:size(obj.nodes,1)));
        end
        function plotSelectedNodeNumbers(obj,selector)
            ninds=find(selector.select(obj.nodes));
            snodes = obj.nodes(ninds,:);
            text(snodes(:,1),snodes(:,2),num2str(ninds));
        end
     end
        
end
