/**
 * @file   data_dumper_inline_impl.hh
 * @author Fabian Barras <fabian.barras@epfl.ch>
 * @date   Wed Sep  3 17:04:05 2014
 *
 * @brief  Implementation of the inline functions of the DataDumper class and Dumper class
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
#if defined(__cpp_lib_to_chars) && (__cpp_lib_to_chars >= 201611L)
#define CRACKLET_HAS_FLOAT_TO_CHARS
#endif

/* -------------------------------------------------------------------------- */
inline char * cRacklet::text_output::formatValue(char * out, Real value) {

#if defined(CRACKLET_HAS_FLOAT_TO_CHARS)
  if (std::isfinite(value))
    return std::to_chars(out, out + max_value_chars, value,
			 std::chars_format::scientific, 9).ptr;
#endif
  // Infinities and NaN (whose spelling is up to the C library), or no
  // floating-point std::to_chars: the same call the standard streams make
  int nb_chars = std::snprintf(out, max_value_chars, "%.9e", value);
  return out + nb_chars;
}

/* -------------------------------------------------------------------------- */
inline char * cRacklet::text_output::formatValue(char * out, UInt value) {

  // a 32-bit unsigned integer has at most 10 decimal digits
  static_assert(sizeof(UInt) <= 4, "reversed_digits is sized for a 32-bit UInt");
  char reversed_digits[16];
  UInt nb_digits = 0;
  do {
    reversed_digits[nb_digits++] = (char)('0' + value % 10);
    value /= 10;
  } while (value != 0);
  while (nb_digits > 0)
    *out++ = reversed_digits[--nb_digits];
  return out;
}

/* -------------------------------------------------------------------------- */
inline bool cRacklet::text_output::streamMatchesFormatValue(const std::ostream & stream) {

  const std::ios::fmtflags default_flags = std::ios::skipws | std::ios::dec;
  bool same_format = (stream.flags() == (default_flags | std::ios::scientific))
    && (stream.precision() == 9)
    && (stream.width() == 0)
    && (stream.getloc() == std::locale::classic());
#if !defined(CRACKLET_HAS_FLOAT_TO_CHARS)
  // snprintf uses the decimal point of the C library locale, the streams
  // always use the one of the "C" locale
  same_format = same_format && (std::strcmp(std::localeconv()->decimal_point, ".") == 0);
#endif
  return same_format;
}

#undef CRACKLET_HAS_FLOAT_TO_CHARS

/* -------------------------------------------------------------------------- */
template<class Action>
inline void Dumper::forFieldData(DataFields field, Action && action) {

  switch (field) {

  case _top_displacements:
  case _bottom_displacements:
  case _normal_displacement_jumps:
  case _shear_displacement_jumps:
  case _top_velocities:
  case _bottom_velocities:
  case _normal_velocity_jumps:
  case _shear_velocity_jumps:
  case _interface_tractions:
  case _top_dynamic_stress:
  case _bottom_dynamic_stress:
  case _top_loading:
  case _bottom_loading: {
    const CrackProfile * data = DataRegister::readData(field);
    action(*data);
    break;
  }

  case _normal_strength:
  case _shear_strength:
  case _maximum_normal_strength:
  case _maximum_shear_strength:
  case _frictional_strength:
  case _static_friction_coefficient:
  case _dynamic_friction_coefficient:
  case _int_friction_coefficient:
  case _state_variable:
  case _friction_coefficient: {
    const std::vector<Real> * data = DataRegister::readData(field);
    action(*data);
    break;
  }
    
  case _id_crack: {
    const std::vector<UInt> * data = DataRegister::readData(field);
    action(*data);
    break;
  }
  default:
    std::stringstream err;
    err << "*** The DataTypes to dump (" << field 
	<< ") is not defined in data_dumper.cc" << std::endl;
    cRacklet::error(err);
    break;
  }
}

/* -------------------------------------------------------------------------- */
inline void Dumper::dump() {

  forFieldData(field_name, [this](const auto & data) { this->dumpValues(data); });
}

/* -------------------------------------------------------------------------- */
inline Dumper::ChunkWriter::ChunkWriter(Dumper & dumper) : file(dumper.file) {

  if (dumper.output_buffer.size() < output_chunk_size)
    dumper.output_buffer.resize(output_chunk_size);
  buffer_begin = dumper.output_buffer.data();
  buffer_end = buffer_begin + dumper.output_buffer.size();
  pending_end = buffer_begin;
}

/* -------------------------------------------------------------------------- */
inline char * Dumper::ChunkWriter::reserve(std::size_t nb_bytes) {

  if ((std::size_t)(buffer_end - pending_end) < nb_bytes) {
    finish();
    // after finish() the whole buffer is free: a larger request cannot be served
    if ((std::size_t)(buffer_end - buffer_begin) < nb_bytes)
      cRacklet::error("Dumper: one entry does not fit in the output buffer");
  }
  return pending_end;
}

/* -------------------------------------------------------------------------- */
inline void Dumper::ChunkWriter::finish() {

  if (pending_end != buffer_begin)
    file.write(buffer_begin, pending_end - buffer_begin);
  pending_end = buffer_begin;
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void Dumper::dump_binary(Bed & data, UInt size) {

  if (size == 0)
    return;

  const std::size_t bed_size = sizeof(data[0]);

  if (stride == 1) {
    // Contiguous values are written straight from the field
    file.write((const char*)(&(data[start])), size*bed_size);
    return;
  }

  ChunkWriter writer(*this);
  for (UInt i = 0; i < size; ++i) {
    char * position = writer.reserve(bed_size);
    std::memcpy(position, &(data[i*stride+start]), bed_size);
    writer.commit(position + bed_size);
  }
  writer.finish();
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void Dumper::dump_text(Bed & data, UInt size) {

  if (size == 0)
    return;

  file << std::scientific << std::setprecision(9);

  if (!cRacklet::text_output::streamMatchesFormatValue(file)) {
    for (UInt i = 0; i < size; ++i) {
      file << data[i*stride+start] << " ";
    }
    return;
  }

  ChunkWriter writer(*this);
  for (UInt i = 0; i < size; ++i) {
    char * position = writer.reserve(cRacklet::text_output::max_value_chars + 1);
    position = cRacklet::text_output::formatValue(position, data[i*stride+start]);
    *position++ = ' ';
    writer.commit(position);
  }
  writer.finish();
}

/* -------------------------------------------------------------------------- */
inline const Real * PointsDumper::stagedValues(UInt p, UInt f) const {

  return staged_values.data() + (staged_offset[f] + p*staged_size[f]);
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void PointsDumper::dump_binary(Bed & data, UInt size) {

  for (UInt i = 0; i < size; ++i) {
    Real to_write = (Real)(data[start*size+i]);
    file.write((char*)(&to_write),sizeof(Real));
  }
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void PointsDumper::dump_text(Bed & data, UInt size) {

  for (UInt i = 0; i < size; ++i) {
    file << std::scientific << std::setprecision(9) << data[start*size+i] << " ";
  }
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void Dumper::dump() {

  const Bed * data_ptr = DataRegister::readData(field_name);
  dumpValues(*data_ptr);
}

/* -------------------------------------------------------------------------- */
template<class Bed>
inline void Dumper::dumpValues(const Bed & data) {

  UInt size = (UInt)(ratio*data.size());
 
  switch (output_format) {

  case _text:
    this->dump_text(data,size);
    break;
  case _binary:
    this->dump_binary(data,size);
    break;
  default:
    cRacklet::error("DataDumper do not know how to dump using this OutputFormat");
    break;      
  }
}

/* -------------------------------------------------------------------------- */
inline DataDumper::DataDumper(SpectralModel & mdl) {

  model = & mdl;
}

/* -------------------------------------------------------------------------- */
inline DataDumper::~DataDumper(){

  std::map<std::string,std::ofstream*>::iterator it;
  for (it = timer.begin(); it != timer.end(); ++it){      
    (it->second)->close();
    delete it->second;
  }
  std::map<std::string,Dumper*>::iterator it_d;
  for (it_d = dumper.begin(); it_d != dumper.end(); ++it_d){      
    delete it_d->second;
  }
}
