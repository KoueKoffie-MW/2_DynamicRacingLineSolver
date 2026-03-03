try 
    matlab.project.convertDefinitionFiles(pwd,matlab.project.DefinitionFiles.SingleFile)
    open('DynamicRacingLineSolver.prj')
catch 
    disp('Project already open')
end