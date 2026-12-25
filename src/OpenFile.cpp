/** @file
 * @brief Open plain or compressed inputs and verify decoder completion.
 */
#include "MagicNumber.h"
#include "OpenFile.h"

#ifdef USE_ZSTD
#include <boost/iostreams/concepts.hpp>
#include <memory>
#include <string>
#include <vector>
#include <zstd.h>

namespace TraceCore {
/// Keep the decoder's frame boundary separate from the underlying file EOF.
class ZstdFilter : public boost::iostreams::multichar_input_filter
{
	// Boost copies its filter. Keep the input buffer and decoder together.
	struct State {
		std::unique_ptr<ZSTD_DStream, decltype(&ZSTD_freeDStream)> decoder{
			ZSTD_createDStream(), ZSTD_freeDStream};
		std::vector<char> bytes = std::vector<char>(ZSTD_DStreamInSize());
		ZSTD_inBuffer input{bytes.data(), 0, 0};
		bool eof = false;
		bool boundary = false;
		bool finished = false;
	};
	std::shared_ptr<State> state = std::make_shared<State>();

public:
	bool initialize()
	{
		return state->decoder && !ZSTD_isError(ZSTD_initDStream(state->decoder.get()));
	}
	bool complete() const { return state->finished && state->boundary; }

	template<typename Source>
	std::streamsize read(Source &src, char *dest, std::streamsize count)
	{
		auto &s = *state;
		ZSTD_outBuffer out{dest, static_cast<size_t>(count), 0};
		while (!s.finished && out.pos == 0) {
			if (s.input.pos == s.input.size && !s.eof) {
				const auto n = boost::iostreams::read(src, s.bytes.data(), s.bytes.size());
				s.eof = n == -1;
				s.input = {s.bytes.data(), s.eof ? 0 : static_cast<size_t>(n), 0};
			}
			// Continue through concatenated frames. At EOF the decoder may
			// still have buffered output, even with no remaining input.
			const bool empty = s.input.pos == s.input.size;
			if (empty && s.boundary) {
				s.finished = true;
				break;
			}
			const size_t result = ZSTD_decompressStream(s.decoder.get(), &out, &s.input);
			s.boundary = result == 0;
			if (ZSTD_isError(result)) {
				std::cerr << (std::string("Decoder error: Zstd: ") + ZSTD_getErrorName(result) + "\n");
				s.finished = true;
				return -1;
			}
			if (empty && out.pos == 0) {
				s.finished = true;
				break;
			}
		}
		return out.pos ? static_cast<std::streamsize>(out.pos) : -1;
	}
};
}
#endif

bool openfile( const char *filename,
               boost::iostreams::filtering_stream<boost::iostreams::input> *in,
               std::ifstream *ifp)
{
	int magicNum;

	magicNum = getMagicNumber(filename);

	if ( magicNum == -1 )
	{
		std::cout << "Error opening " << filename << "\n";
		return(false);
	}


	if (magicNum == MAGICNUMBER_ZSTD) {
#ifdef USE_ZSTD
		TraceCore::ZstdFilter filter;
		if (!filter.initialize()) {
			std::cerr << "Cannot initialize Zstd input " << filename << "\n";
			return false;
		}
		in->push(filter);
		ifp->open(filename, std::ios::binary);
#else
		std::cerr << "This build lacks Zstd support for input " << filename << "\n";
		return false;
#endif
	}
#ifdef USE_ZLIB
	if ( magicNum == MAGICNUMBER_GZIP )
	{
		in->push(boost::iostreams::gzip_decompressor());
		ifp->open(filename,std::ios::in|std::ios::binary);
	}
#endif
#ifdef USE_BZIP2
	if ( magicNum == MAGICNUMBER_BZIP2 )
	{
		in->push(boost::iostreams::bzip2_decompressor());
		ifp->open(filename,std::ios::in|std::ios::binary);
	}
#endif
#ifdef USE_LZMA
	if ( magicNum == MAGICNUMBER_LZMA )
	{
		in->push(lzma_input_filter());
		ifp->open(filename,std::ios::in|std::ios::binary);
	}
#endif

	if ( magicNum == MAGICNUMBER_UNKNOWN )
		ifp->open(filename,std::ios::in);

	if ( !ifp->is_open() )
	{
		std::cerr << "Error: can not open this type of file. " << filename << "\n";
		return(false);
	}

	in->push(*ifp);
	return(true);
}

bool completeInputStream(boost::iostreams::filtering_istream &in)
{
	if (in.bad() || !in.eof())
		return false;
#ifdef USE_ZSTD
	if (auto *zstd = in.component<TraceCore::ZstdFilter>(0))
		return zstd->complete();
#endif
#ifdef USE_LZMA
	if (auto *xz = in.component<lzma_input_filter>(0))
		return xz->complete();
#endif
	return true;
}
