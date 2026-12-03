/**
 * @file   data_dumper.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @date   Wed Sep  3 17:04:05 2014
 *
 * @brief  Classes dealing with outputs production from SpectralModel fields
 * @brief  Dumper are object used to produce the desired output while DataDumper manage them     
 *
 * @section LICENSE
 *
 * cRacklet - A spectral boundary integral method for interface fracture simulation
 * Copyright (©) 2012 - 2013 Fabian Barras
 *               2014 EPFL (Ecole Polytechnique Fédérale de Lausanne)
 *               Laboratory (LSMS - Laboratoire de Simulation en Mécanique des Solides)
 * 
 * cRacklet is the result of a collaboration between the Computational Solid Mechanics 
 * Laboratory (LSMS) of Ecole Polytechnique Fédérale de Lausanne (EPFL), Switzerland 
 * and the Department of Aerospace Engineering of the University of Illinois at 
 * Urbana-Champaign, United States of America.
 * 
 * cRacklet is free software: you can redistribute it and/or modify it under the terms 
 * of the GNU General Public License as published by the Free Software Foundation, 
 * either version 3 of the License, or (at your option) any later version.
 * 
 * cRacklet is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; 
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  
 * See the GNU General Public License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with this program.  
 * If not, see <http://www.gnu.org/licenses/>.
 */
/* -------------------------------------------------------------------------- */
#ifndef __DATA_DUMPER__
#define __DATA_DUMPER__
/* -------------------------------------------------------------------------- */
#include "cRacklet_common.hh"
#include "data_register.hh"
#include "spectral_model.hh"
#include "crack_profile.hh"
#include <iostream>
#include <iomanip>
#include <typeinfo>
#include <vector>
#include <map>
#include <string>
#include <clocale>
#include <cstdio>
#include <cstring>
#include <locale>
#include <type_traits>
#if __has_include(<charconv>)
#include <charconv>
#endif

/* -------------------------------------------------------------------------- */
// Format of generated output files: text or binary files
enum OutputFormat {
  _text,
  _binary
};

// A list of fields preset by default when using PointDumper
static std::vector<DataFields> standard_fields_history =
  {_normal_strength,_shear_strength,_interface_tractions,_normal_displacement_jumps,
   _shear_displacement_jumps, _normal_velocity_jumps, _shear_velocity_jumps,
   _top_velocities};

static std::vector<IntegratorTypes> standard_energy_integrators =
  {_normal_fracture_energy, _shear_fracture_energy, _frictional_energy, _radiated_energy};

static std::vector<std::string> standard_energy_names =
  {"Normal fracture energy", "Shear fracture energy", "Frictional energy", "Radiated energy"};

/* -------------------------------------------------------------------------- */
// Formatting of numbers in text output files.
//
// Text dumps print each value as `stream << std::scientific << std::setprecision(9)
// << value << " "`. Going through the stream for every value is slow, so dumpers
// format the values into a buffer with the functions below and write the buffer
// in large pieces. The characters are the same: both libstdc++ and libc++ print
// a double in this mode with snprintf("%.9e") in the "C" locale, and
// std::to_chars is specified to give that same result for finite values. The
// unit test test_text_output_format.cc checks the equivalence on edge cases and
// random values.
namespace cRacklet {
namespace text_output {
  // Upper bound on the number of characters formatValue writes for one value
  static const UInt max_value_chars = 32;
  // Write value as a stream in std::scientific mode with precision 9 prints it
  // in the classic locale. Returns a pointer past the last character written.
  inline char * formatValue(char * out, Real value);
  // Write value as a stream prints an unsigned integer in decimal base
  inline char * formatValue(char * out, UInt value);
  // True if stream, already set to std::scientific and precision 9, prints
  // numbers exactly as formatValue does: no other format flag, no field width
  // and the classic locale. Otherwise dumpers fall back to stream insertion.
  inline bool streamMatchesFormatValue(const std::ostream & stream);
}
}

/* -------------------------------------------------------------------------- */
/* -------------------------------------------------------------------------- */
// Dumper class managing simulation data output to file
class Dumper {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  Dumper(){};
  // Dumper is created providing field to dump, which amout (ratio),
  // the stride to appy while dumping and the first position to dump. 
  Dumper(DataFields field, Real data_ratio,
	 UInt data_stride, UInt data_start) {
    field_name=field;
    ratio = data_ratio;
    stride=data_stride;
    start=data_start;
  }
  virtual ~Dumper() {if (file.is_open()) file.close();}
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */  
  // Initialize Dumper with the name of output file and its format
  void init(const std::string & filename, OutputFormat out_for=_text) {
    output_format = out_for;
    switch (out_for) {
    case _text:
      file.open(filename.c_str());
      break;
    case _binary:
      file.open(filename.c_str(),std::ios::out|std::ios::binary);
      break;
    default:
      cRacklet::error("DataDumper don't know how to open file using this OutputFormat");
      break;
    }
  }
  // Print a backspace in the output file
  void endl(){if(output_format==_text){file << std::endl;}}
  // Accessor to Dumper's ofstream
  std::ofstream & getFile(){return file;}
  // Output current state of registered data
  virtual inline void dump();

protected:
  // Output current state of registered data of type Bed
  // (kept because it is part of upstream's API; dump() no longer calls it)
  template<class Bed>
  inline void dump();
  // Call action(data) where data is the registered field, typed as
  // CrackProfile, std::vector<Real> or std::vector<UInt> depending on the field
  template<class Action>
  inline void forFieldData(DataFields field, Action && action);

  // Collects the bytes of a dump in output_buffer and writes them to file in
  // pieces of output_chunk_size bytes. A dump then costs a few write calls
  // instead of one stream operation per value, and the memory used does not
  // grow with the size of the field.
  class ChunkWriter {
  public:
    inline ChunkWriter(Dumper & dumper);
    // Position where up to nb_bytes can be written, writing out the pending
    // bytes first if the buffer is too full
    inline char * reserve(std::size_t nb_bytes);
    // Mark the bytes up to end (as returned by reserve, plus what was written) as pending
    inline void commit(char * end) { pending_end = end; }
    // Write out the pending bytes
    inline void finish();
  private:
    std::ofstream & file;
    char * buffer_begin;
    char * buffer_end;
    char * pending_end;
  };
  static constexpr std::size_t output_chunk_size = 1 << 16;

private:
  // Output the selected part (ratio, stride, start) of data
  template<class Bed>
  inline void dumpValues(const Bed & data);
  // Dumping methods for OutputFormat _text
  template<class Bed>
  inline void dump_text(Bed & data, UInt size);
  // Dumping methods for OutputFormat _binary
  template<class Bed>
  inline void dump_binary(Bed & data, UInt size);
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
protected:
  //Format use to output data in a file
  OutputFormat output_format;
  //Name of the output file
  std::ofstream file;
  //Name of the field dumped by the Dumper (use to access data through DataRegister) 
  DataFields field_name;
  //Ratio of the total number of data that will be dumped
  Real ratio;
  //First position to be dumped to the output file
  UInt start;
  //Stride to move within data while dumping
  UInt stride;
private:
  //Storage of the ChunkWriter, allocated by the first ChunkWriter
  std::vector<char> output_buffer;
};

/* -------------------------------------------------------------------------- */
/* -------------------------------------------------------------------------- */
// Daughter Dumper use to dump several fields at some specific interface positions
class PointsDumper: public Dumper {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  //Construct an object by specifying the fields and the position (btw 0 and total_n_ele)
  //where to output fields value 
  PointsDumper(std::vector<DataFields> data_fields,
	       std::vector<UInt> points_to_dump, UInt total_nb_elem) : 
    points(points_to_dump), fields(data_fields), nb_elements(total_nb_elem) {
    this->ratio = 1.0/(Real)(total_nb_elem);
    this->stride=1;
  }
  ~PointsDumper(){};
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  // Output current state of registered data
  void dump();

  // Write the size values of point start of data, as text or as Real binary.
  // Kept because they are part of upstream's API; dump() no longer calls them.
  template<class Bed>
  inline void dump_text(Bed & data, UInt size);
  template<class Bed>
  inline void dump_binary(Bed & data, UInt size);

private:
  // Write the values gathered in staged_values in the order of the output
  // file: point after point, and for each point field after field
  void writeStagedText();
  void writeStagedBinary();
  // The staged values of field f at the p-th point. For a field without
  // values at the end of the list, this is the end of staged_values, an
  // address that staged_values[] must not be used to form.
  inline const Real * stagedValues(UInt p, UInt f) const;
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
  //Position of interest where to dump fields
  std::vector<UInt> points;
  //Fields of interest to dump
  std::vector<DataFields> fields;
  //Number of interface points, which divides the size of every field
  UInt nb_elements;
  //Values of the current dump grouped by field: the values of field f at the
  //p-th point start at staged_offset[f]+p*staged_size[f]
  std::vector<Real> staged_values;
  //Number of values per point of each field (1 for scalars, 3 for vectors)
  std::vector<UInt> staged_size;
  //Position of the first value of each field in staged_values
  std::vector<std::size_t> staged_offset;
  //Whether each field holds integers (printed without exponent in text files)
  std::vector<bool> staged_is_integer;
};

/* -------------------------------------------------------------------------- */
/* -------------------------------------------------------------------------- */
// Daughter Dumper use to compute and dump quantities integrated along the interface
class IntegratorsDumper: public Dumper {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  //Construct an object by specifying the different types of integrator wanted, the integration domain
  // and the initial time
  IntegratorsDumper(std::vector<IntegratorTypes> types,
		    std::vector<std::string> integrator_names,
		    std::vector<UInt> integration_domain,
		    Real time, Real dA) {

    for (UInt i = 0; i < types.size(); ++i) {
      Integrator * new_integ = new Integrator(integration_domain,types[i],time,dA);
      integrators.push_back(new_integ);
      DataRegister::registerComputer(integrator_names[i],new_integ);
    }    
  }
  
  IntegratorsDumper(std::vector<IntegratorTypes> types,
		    std::vector<std::string> integrator_names,
		    UInt integration_width,
		    Real time, Real dA,
		    UInt crack_start, UInt crack_end) {
    for (UInt i = 0; i < types.size(); ++i) {
      Integrator * new_integ = new SurfingIntegrator(integration_width,types[i],time,dA,
						     crack_start,crack_end);
      integrators.push_back(new_integ);
      DataRegister::registerComputer(integrator_names[i],new_integ);
    }    
  }
  virtual ~IntegratorsDumper(){
    std::vector<Integrator*>::iterator it;
    for (it = integrators.begin(); it != integrators.end(); ++it){
      delete *it;
    }
  }
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
  // Output current state of registered integrators
  void dump();
 
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
  //Map of integrators to compute and dump
  std::vector<Integrator*> integrators;
};

/* -------------------------------------------------------------------------- */
/* -------------------------------------------------------------------------- */
/**
 * @class  DataDumper data_dumper.hh
 *
 * Dumpers manager interfacing with users
 *
*/
class DataDumper {
  /* ------------------------------------------------------------------------ */
  /* Constructors/Destructors                                                 */
  /* ------------------------------------------------------------------------ */
public:
  
  /** Constructor
      @param mdl : (SpectralModel) reference to the associated SpectralModel
  */
  DataDumper(SpectralModel & mdl);
  /// Default destructor
  virtual ~DataDumper();
  
  /* ------------------------------------------------------------------------ */
  /* Methods                                                                  */
  /* ------------------------------------------------------------------------ */
public:

  /// Create a Dumper to output a field of given type into filename
  /// Eventually specify which amout (ratio) of the full data,
  /// the stride to appy while dumping and the first position to dump.
  void initDumper(const std::string filename, DataFields type, Real ratio_of_nele=1.0,
		  UInt stride=1, UInt start=0, OutputFormat format=_text);
  /// Create a Dumper to output vectorial field (of size n_ele*dim).
  /// Options are the same than initDumper + one entry to specify which direction to dump  
  void initVectorDumper(const std::string filename, DataFields type, UInt dimension_to_dump,
			Real ratio_of_nele=1.0, UInt stride=1, UInt start=0, OutputFormat format=_text);
  /// Create a PointsDumper to output a list of fields at precise interface position specified
  /// in points_to_dump. IMPORTANT: With binary mode, every data is written in the format of Real data type ! 
  void initPointsDumper(const std::string filename, std::vector<DataFields> fields,
			std::vector<UInt> points_to_dump, OutputFormat format=_text);
  /// Create a PointsDumper as above but using the standard output fields listed on top of this file
  void initPointsDumper(const std::string filename, std::vector<UInt> points_to_dump, OutputFormat format=_text);
  /// Create a PointsDumper of standard fields along nb_obs_points between elements start and end  
  void initPointsDumper(const std::string filename, UInt start, UInt end, UInt nb_obs_points, OutputFormat format=_text);
  /// Create a IntegratorsDumper to compute/output a list of integration types along a given integration domain
  /// Each integration type gets an associated name used for registration in the DataRegister
  void initIntegratorsDumper(const std::string filename, std::vector<UInt> integration_domain,
			     std::vector<IntegratorTypes> inte_types=standard_energy_integrators,
			     std::vector<std::string> integrator_names=standard_energy_names,
			     OutputFormat format=_text);
  /// Create a IntegratorsDumper with standard energies within a rectangular subset of the plane between start and en corner 
  void initIntegratorsDumper(const std::string filename, std::vector<Real> start_corner,
			     std::vector<Real> end_corner, OutputFormat format=_text);
  /// Create a IntegratorsDumper with standard energies integrated over the entire plane
  void initIntegratorsDumper(const std::string filename, OutputFormat format=_text);
  /// Create a IntegratorsDumper which follows the propagating tip with an integration domain of a given width
  /// Crack position is tracked between crack_start and crack_end
  void initSurfingIntegratorsDumper(const std::string filename,  UInt integration_width,
				    UInt crack_start, UInt crack_end,
				    std::vector<IntegratorTypes> inte_types,
				    std::vector<std::string> integrator_names, OutputFormat format=_text); 
  /// Generate an output of current model state to given file 
  void dump(std::string filename);
  /// Generate output from every created dumper at once
  void dumpAll();

private:

  //Initialize output timer related to a precise Dumper identified by its related filename
  void initTimer(std::string filenname);
  //Print current simulation time 
  void printTime(const std::string & filename);
  //Dump one Dumper, end its line and print the time to its timer file
  void dumpAndPrintTime(const std::string & filename, Dumper & output);

public:
  
  /* ------------------------------------------------------------------------ */
  /* Class Members                                                            */
  /* ------------------------------------------------------------------------ */
private:
 
  //Model generating the data dumped
  SpectralModel * model;
  //Map containing all the created Dumpers identified by the filename they are writing
  std::map<std::string,Dumper*> dumper;
  // Map between the timer of a given output file and the ofstream use to dump time information
  std::map<std::string,std::ofstream*> timer;
};

/* -------------------------------------------------------------------------- */
/* inline functions                                                           */
/* -------------------------------------------------------------------------- */

#include "data_dumper_inline_impl.hh"

#endif /* __DATA_DUMPER__ */
