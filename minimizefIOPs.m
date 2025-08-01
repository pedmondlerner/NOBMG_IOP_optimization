function [x,fval,exitflag,output] = minmizefIOPs(xk0)
    options = optimset('Display','iter','PlotFcns',@optimplotfval,'OutputFcn',@outfun);
     [x,fval,exitflag,output] = fminsearch(@costfun,xk0,options) 
 function stop = outfun(x,optimValues,state)
   global Y Proc;
   stop = false;
   i=optimValues.iteration;
   Y(i+1)=optimValues.fval;
   Proc{i+1} = optimValues.procedure;
 end
 


 function [fun]=costfun(x);

   global p obioS

   [f,freal,PARmat_est,PARmat_real_est] = obio_IOPs_main_opt_fbnd(x);
   f = double(f);
   PARtot = obioS.PARtot;
   PARtot = double(PARtot);

    fun=(x-p.x0)'*inv(p.C0)*(x-p.x0) + (((PARtot)-(f)))'*inv(p.Cf)*(((PARtot)-(f))); % for fminserach
    %fun =  (((PARtot)-(f)))'*inv(p.Cf)*(((PARtot)-(f))); % for fminserachbnd
 end
    
end
