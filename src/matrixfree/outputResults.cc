//outputResults() method for MatrixFreePDE class

#ifndef OUTPUTRESULTS_MATRIXFREE_H
#define OUTPUTRESULTS_MATRIXFREE_H
//this source file is temporarily treated as a header file (hence
//#ifndef's) till library packaging scheme is finalized

//output results
template <int dim>
void MatrixFreePDE<dim>::outputResults(){
  //log time
  computing_timer.enter_section("matrixFreePDE: output");

  //create DataOut object
  DataOut<dim> data_out;
  std::cout <<  "fields: " << fields.size() << std::endl;
  //loop over fields

  for(unsigned int fieldIndex=0; fieldIndex<fields.size(); fieldIndex++){
    //mark field as scalar/vector
    std::vector<DataComponentInterpretation::DataComponentInterpretation> dataType \
      (fields[fieldIndex].numComponents,				\
       (fields[fieldIndex].type==SCALAR ?				\
	DataComponentInterpretation::component_is_scalar:		\
	DataComponentInterpretation::component_is_part_of_vector));
    //add field to data_out
    std::vector<std::string> solutionNames (fields[fieldIndex].numComponents, fields[fieldIndex].name.c_str());
    data_out.add_data_vector(*dofHandlersSet[fieldIndex], *solutionSet[fieldIndex], solutionNames, dataType);  
  }
  
  data_out.build_patches (finiteElementDegree);
  
  //write to results file
  //file name
  std::ostringstream cycleAsString;
  cycleAsString << std::setw(std::ceil(std::log10(totalIncrements))+1) << std::setfill('0') << currentIncrement;
  char vtkFileName[100];
  sprintf(vtkFileName, "solution-%s.%u.vtk", cycleAsString.str().c_str(),Utilities::MPI::this_mpi_process(MPI_COMM_WORLD));
  std::ofstream output (vtkFileName);

  //write to file
  data_out.write_vtk (output);
  pcout << "Output written to:" << vtkFileName << "\n\n";

  //log time
  computing_timer.exit_section("matrixFreePDE: output"); 
}

#endif
