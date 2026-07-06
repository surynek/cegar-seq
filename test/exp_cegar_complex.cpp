/*================================================================*/
/*
 * Author:  Pavel Surynek, 2023 - 2026
 * Company: Prusa Research
 *
 * File:    exp_cegar_complex.cpp
 *
 * Object preprocessing preprocess priting via SMT.
 */
/*================================================================*/


#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <math.h>

#include <chrono>
#include <cstddef>
#include <vector>
#include <iostream>
#include <ctime>
#include <iomanip>
#include <numeric>

#include <future>

#include "libslic3r/ExPolygon.hpp"
#include "libslic3r/ConvexHull.hpp"
#include "libslic3r/SVG.hpp"

#include <z3++.h>

#include "prusaparts.hpp"

#include "seq_defs.hpp"

#include "seq_sequential.hpp"
#include "seq_preprocess.hpp"
#include "seq_utilities.hpp"

#include "exp_cegar_complex.hpp"


/*----------------------------------------------------------------*/

using namespace z3;

using namespace Slic3r;
using namespace Slic3r::Geometry;

using namespace Sequential;


/*----------------------------------------------------------------*/

const int EXP_MAX_OBJECT_COUNT = 64;
const int EXP_ATTEMPTS_PER_COUNT = 100;

const double SECONDS_PER_MICROSECOND = 1000000.0;


/*----------------------------------------------------------------*/

int exp_cegar_complex_1(void)
{
    clock_t start, finish;
    
    printf("Complex experimenting CEGAR 1 ...\n");

    SolverConfiguration solver_configuration;
    solver_configuration.decimation_precision = SEQ_DECIMATION_PRECISION_LOW;
    solver_configuration.object_group_size = 4;    

    PrinterGeometry printer_geometry;

    printf("Loading printer geometry ...\n");
    int result = load_printer_geometry_from_file("../printers/printer_geometry.mk4.compatibility.txt", printer_geometry);
    
    if (result != 0)
    {
	printf("Cannot load printer geometry (code: %d).\n", result);
	return result;
    }
    solver_configuration.setup(printer_geometry);
    printf("Loading printer geometry ... finished\n");    
    
    printf("Loading objects ...\n");    
    std::vector<ObjectToPrint> all_objects_to_print = load_exported_data_from_file("../data/arrange_data_export.mk3s_parts.txt");
    printf("Loading objects ... finished\n");

    /*
    for (auto& object_to_print: objects_to_print)
    {
	object_to_print.glued_to_next = true;
    }
    */

    for (int object_count = 10; object_count <= EXP_MAX_OBJECT_COUNT; ++object_count)
    {
	for (int attempt = 0; attempt < EXP_ATTEMPTS_PER_COUNT; ++attempt)
	{
	    std::vector<ObjectToPrint> objects_to_print;
	    
	    for (int i = 0; i < object_count; ++i)
	    {
		int r = rand() % all_objects_to_print.size();
		objects_to_print.push_back(all_objects_to_print[r]);
	    }
    
	    std::vector<ScheduledPlate> scheduled_plates;
	    //printf("Scheduling objects for sequential print ...\n");
	    auto precise_start = std::chrono::high_resolution_clock::now();
	    start = clock();

	    /*
	    scheduled_plates = schedule_ObjectsForSequentialPrint_viaCombinedPortfolio(solver_configuration,
										       printer_geometry,
										       objects_to_print,
										       [](int progress) { printf("Progress: %d\n", progress); });
            */
	    
	    scheduled_plates = schedule_ObjectsForSequentialPrint(solver_configuration,
								  printer_geometry,
								  objects_to_print,
								  [](int progress) { /*printf("Progress: %d\n", progress);*/ });	    

	    auto precise_finish = std::chrono::high_resolution_clock::now();
	    finish = clock();    
	    //printf("Solving time: %.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
	    printf("%d\t%d\t", object_count, attempt);
	    double precise_diff = std::chrono::duration_cast<std::chrono::microseconds>(precise_finish - precise_start).count() / SECONDS_PER_MICROSECOND;
	    /*std::chrono::microseconds*/
	    printf("%.3f\t", precise_diff);
	    /*
	    printf("%.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
	    std::cout << " " << precise_diff << "\t";
	    */
	
	    //printf("Object scheduling for sequential print SUCCESSFUL !\n");
	    
	    //printf("Number of plates: %ld\n", scheduled_plates.size());
	    printf("%ld\t", scheduled_plates.size());
	
	    for (unsigned int plate = 0; plate < scheduled_plates.size(); ++plate)
	    {
	        //printf("  Number of objects on plate: %ld\n", scheduled_plates[plate].scheduled_objects.size());
		printf("%ld\t", scheduled_plates[plate].scheduled_objects.size());

	        /*
	        for (const auto& scheduled_object: scheduled_plates[plate].scheduled_objects)
	        {
		    cout << "    ID: " << scheduled_object.id << "  X: " << scheduled_object.x << "  Y: " << scheduled_object.y << endl;
	        }
	        */
	    }
	    auto check_start = std::chrono::high_resolution_clock::now();	    
	    start = clock();    
	    //printf("Checking sequential printability ...\n");

	    bool printable = check_ScheduledObjectsForSequentialPrintability(solver_configuration,
									     printer_geometry,
									     objects_to_print,
									     scheduled_plates);
	    auto check_finish = std::chrono::high_resolution_clock::now();
	    
	    if (!printable)
	    {
		printf("not printable");
	    }
	    printf("\n");
	    //printf("  Scheduled/arranged objects are sequentially printable: %s\n", (printable ? "YES" : "NO"));
	    //printf("Checking sequential printability ... finished\n");
	    finish = clock();
	    fflush(stdout);
	    //printf("Checking time: %.3f\n", (finish - start) / (double)CLOCKS_PER_SEC);    
	}
    }
    printf("Complex experimenting CEGAR 1 ... finished\n");

    return 0;
}


int exp_cegar_complex_2(void)
{
    clock_t start, finish;
    
    printf("Complex experimenting CEGAR 2 ...\n");

    SolverConfiguration solver_configuration;
    solver_configuration.decimation_precision = SEQ_DECIMATION_PRECISION_LOW;
    solver_configuration.object_group_size = 4;
    solver_configuration.no_vertical_details = true;

    PrinterGeometry printer_geometry;

    printf("Loading printer geometry ...\n");
    //int result = load_printer_geometry_from_file("../printers/printer_geometry.mk4.compatibility.txt", printer_geometry);
    int result = load_printer_geometry_from_file("../printers/printer_geometry.mk4.no-vertical-details.txt", printer_geometry);    
    
    if (result != 0)
    {
	printf("Cannot load printer geometry (code: %d).\n", result);
	return result;
    }
    solver_configuration.setup(printer_geometry);
    printf("Loading printer geometry ... finished\n");    
    
    printf("Loading objects ...\n");    
    std::vector<ObjectToPrint> all_objects_to_print = load_exported_data_from_file("../data/arrange_data_export.mk3s_parts.txt");
    printf("Loading objects ... finished\n");

    /*
    for (auto& object_to_print: objects_to_print)
    {
	object_to_print.glued_to_next = true;
    }
    */

    for (int object_count = 10; object_count <= EXP_MAX_OBJECT_COUNT; ++object_count)
    {
	for (int attempt = 0; attempt < EXP_ATTEMPTS_PER_COUNT; ++attempt)
	{
	    std::vector<ObjectToPrint> objects_to_print;
	    
	    for (int i = 0; i < object_count; ++i)
	    {
		int r = rand() % all_objects_to_print.size();
		objects_to_print.push_back(all_objects_to_print[r]);
	    }
    
	    std::vector<ScheduledPlate> scheduled_plates;
	    //printf("Scheduling objects for sequential print ...\n");
	    auto precise_start = std::chrono::high_resolution_clock::now();
	    start = clock();

	    /*
	    scheduled_plates = schedule_ObjectsForSequentialPrint_viaCombinedPortfolio(solver_configuration,
										       printer_geometry,
										       objects_to_print,
										       [](int progress) { printf("Progress: %d\n", progress); });
            */
	    
	    scheduled_plates = schedule_ObjectsForSequentialPrint(solver_configuration,
								  printer_geometry,
								  objects_to_print,
								  [](int progress) { /*printf("Progress: %d\n", progress);*/ });	    

	    auto precise_finish = std::chrono::high_resolution_clock::now();
	    finish = clock();    
	    //printf("Solving time: %.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
	    printf("%d\t%d\t", object_count, attempt);
	    double precise_diff = std::chrono::duration_cast<std::chrono::microseconds>(precise_finish - precise_start).count() / SECONDS_PER_MICROSECOND;
	    /*std::chrono::microseconds*/
	    printf("%.3f\t", precise_diff);
	    /*
	    printf("%.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
	    std::cout << " " << precise_diff << "\t";
	    */
	
	    //printf("Object scheduling for sequential print SUCCESSFUL !\n");
	    
	    //printf("Number of plates: %ld\n", scheduled_plates.size());
	    printf("%ld\t", scheduled_plates.size());
	
	    for (unsigned int plate = 0; plate < scheduled_plates.size(); ++plate)
	    {
	        //printf("  Number of objects on plate: %ld\n", scheduled_plates[plate].scheduled_objects.size());
		printf("%ld\t", scheduled_plates[plate].scheduled_objects.size());

	        /*
	        for (const auto& scheduled_object: scheduled_plates[plate].scheduled_objects)
	        {
		    cout << "    ID: " << scheduled_object.id << "  X: " << scheduled_object.x << "  Y: " << scheduled_object.y << endl;
	        }
	        */
	    }
	    auto check_start = std::chrono::high_resolution_clock::now();	    
	    start = clock();    
	    //printf("Checking sequential printability ...\n");

	    bool printable = check_ScheduledObjectsForSequentialPrintability(solver_configuration,
									     printer_geometry,
									     objects_to_print,
									     scheduled_plates);
	    auto check_finish = std::chrono::high_resolution_clock::now();
	    
	    if (!printable)
	    {
		printf("not printable");
	    }
	    printf("\n");
	    //printf("  Scheduled/arranged objects are sequentially printable: %s\n", (printable ? "YES" : "NO"));
	    //printf("Checking sequential printability ... finished\n");
	    finish = clock();
	    fflush(stdout);
	    //printf("Checking time: %.3f\n", (finish - start) / (double)CLOCKS_PER_SEC);    
	}
    }
    printf("Complex experimenting CEGAR 2 ... finished\n");

    return 0;
}


int exp_cegar_complex_3(void)
{
    clock_t start, finish;
    
    printf("Complex experimenting CEGAR 3 ...\n");

    SolverConfiguration solver_configuration;
    solver_configuration.decimation_precision = SEQ_DECIMATION_PRECISION_LOW;
    solver_configuration.object_group_size = 4;
    solver_configuration.no_vertical_details = true;

    PrinterGeometry printer_geometry;

    printf("Loading printer geometry ...\n");
    //int result = load_printer_geometry_from_file("../printers/printer_geometry.mk4.compatibility.txt", printer_geometry);
    int result = load_printer_geometry_from_file("../printers/printer_geometry.mk4.no-vertical-details.txt", printer_geometry);    
    
    if (result != 0)
    {
	printf("Cannot load printer geometry (code: %d).\n", result);
	return result;
    }
    solver_configuration.setup(printer_geometry);
    printf("Loading printer geometry ... finished\n");    
    
    printf("Loading objects ...\n");    
    std::vector<ObjectToPrint> all_objects_to_print = load_exported_data_from_file("../data/arrange_data_export.mk3s_parts.txt");
    printf("Loading objects ... finished\n");

    /*
    for (auto& object_to_print: objects_to_print)
    {
	object_to_print.glued_to_next = true;
    }
    */

    for (int object_count = 10; object_count <= EXP_MAX_OBJECT_COUNT; ++object_count)
    {
	std::vector<string> portfolio_of_results;
	std::vector<std::future<string> > portfolio_of_futures;
	
	portfolio_of_futures.resize(EXP_ATTEMPTS_PER_COUNT);
	portfolio_of_results.resize(EXP_ATTEMPTS_PER_COUNT);    
	
	for (int attempt = 0; attempt < EXP_ATTEMPTS_PER_COUNT; ++attempt)
	{
	    portfolio_of_futures[attempt] = std::async(
		[&](void) -> string
		{
		    string output;
		    std::vector<ObjectToPrint> objects_to_print;
	    
		    for (int i = 0; i < object_count; ++i)
		    {
			int r = rand() % all_objects_to_print.size();
			objects_to_print.push_back(all_objects_to_print[r]);
		    }
		    
		    std::vector<ScheduledPlate> scheduled_plates;
	            //printf("Scheduling objects for sequential print ...\n");
		    auto precise_start = std::chrono::high_resolution_clock::now();
		    start = clock();

	            /*
		      schedule	d_plates = schedule_ObjectsForSequentialPrint_viaCombinedPortfolio(solver_configuration,	
		      printer_geometry,
		      objects_to_print,
		      [](int progress) { printf("Progress: %d\n", progress); });
		    */
	    
		    scheduled_plates = schedule_ObjectsForSequentialPrint(solver_configuration,
									  printer_geometry,
									  objects_to_print,
									  [](int progress) { /*printf("Progress: %d\n", progress);*/ });	    

		    auto precise_finish = std::chrono::high_resolution_clock::now();
		    finish = clock();    
	            //printf("Solving time: %.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
		    //printf("%d\t%d\t", object_count, attempt);
		    output += std::to_string(object_count) + "\t" + std::to_string(attempt) + "\t";
		    double precise_diff = std::chrono::duration_cast<std::chrono::microseconds>(precise_finish - precise_start).count() / SECONDS_PER_MICROSECOND;
		    char precise_diff_str[256];
		    std::sprintf(precise_diff_str, "%.3f", precise_diff);
		    
	            /*std::chrono::microseconds*/
		    //printf("%.3f\t", precise_diff);
		    output +=  precise_diff_str;
		    output += "\t";
		    /*	
			printf("%.3f\t", (finish - start) / (double)CLOCKS_PER_SEC);
			std::cout << " " << precise_diff << "\t";
		    */
	
		    //printf("Object scheduling for sequential print SUCCESSFUL !\n");
	    
		    //printf("Number of plates: %ld\n", scheduled_plates.size());
		    //printf("%ld\t", scheduled_plates.size());
		    output += std::to_string( scheduled_plates.size()) + "\t";
	
		    for (unsigned int plate = 0; plate < scheduled_plates.size(); ++plate)
		    {
			//printf("  Number of objects on plate: %ld\n", scheduled_plates[plate].scheduled_objects.size());
			//printf("%ld\t", scheduled_plates[plate].scheduled_objects.size());
			output += std::to_string(scheduled_plates[plate].scheduled_objects.size()) + "\t";

			/*
			  for (const auto& scheduled_object: scheduled_plates[plate].scheduled_objects)
	                  {
			    cout << "    ID: " << scheduled_object.id << "  X: " << scheduled_object.x << "  Y: " << scheduled_object.y << endl;
			    }	
	        */ 
		    }
		    auto check_start = std::chrono::high_resolution_clock::now();	    
		    start = clock();    
	    //printf("Checking sequential printability ...\n");

		    bool printable = check_ScheduledObjectsForSequentialPrintability(solver_configuration,
										     printer_geometry,
										     objects_to_print,
										     scheduled_plates);
		    auto check_finish = std::chrono::high_resolution_clock::now();
	    
		    if (!printable)
		    {
			//printf("not printable");
			output += "not printable";
		    }
		    //printf("\n");
		    finish = clock();
		    fflush(stdout);

		    return output;
		});
	}
	for (int attempt = 0; attempt < EXP_ATTEMPTS_PER_COUNT; ++attempt)
	{
	    portfolio_of_results[attempt] = portfolio_of_futures[attempt].get();
	}
	for (int attempt = 0; attempt < EXP_ATTEMPTS_PER_COUNT; ++attempt)
	{
	    cout << portfolio_of_results[attempt] << endl;
	}	
    }
    printf("Complex experimenting CEGAR 3 ... finished\n");    
    
    return 0;
}


/*----------------------------------------------------------------*/

int main(int SEQ_UNUSED(argc), char **SEQ_UNUSED(argv))
{
    //exp_cegar_complex_1();
    //exp_cegar_complex_2();    
    exp_cegar_complex_3();

    return 0;
}

