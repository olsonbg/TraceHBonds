/**
 * \file
 * \date  21 May 2015
 * \brief Input fiter for boost iostreams
 *
 * \todo Find the source of this file, it's not mine, but free from LZMA people
 * I think.
 *
 **/
#ifndef _tracehbonds_lzma_h
#define _tracehbonds_lzma_h
#include <boost/iostreams/char_traits.hpp>
#include <boost/iostreams/concepts.hpp>
#include <boost/iostreams/operations.hpp>
#include <boost/iostreams/read.hpp>
#include <boost/asio/basic_streambuf.hpp>
#include <iostream>
#include <lzma.h>

/**
 *
 * input fiter for boost iostreams
 *
 **/
class lzma_input_filter : public boost::iostreams::input_filter {
	private:
		lzma_stream strm;
		uint8_t inbuf[BUFSIZ];
		uint8_t outbuf[BUFSIZ];
		// lzma_ret retcode;
		size_t out_size;
		size_t out_curr;
		bool lzma_done; // No more compressed input.
		bool failed = false;
		bool streamEnd = false; // Decoder verified the complete stream.


		template<typename Source> bool getraw(Source &src)
		{
			if (strm.avail_in == 0 && !lzma_done)
			{
				int c;
				strm.next_in = inbuf;

				unsigned int i = 0;
				while( i < sizeof(inbuf) )
				{
					if ( (c = boost::iostreams::get(src)) == EOF ||
						 c == boost::iostreams::WOULD_BLOCK)
					{
						lzma_done = true;
						break;
					}

					inbuf[i] = static_cast<uint8_t>(std::string::traits_type::to_char_type(c));
					++i;
				}
				// for(i=0; (i< sizeof(inbuf)) &&
				//     ( ((c=boost::iostreams::get(src)) != EOF) || ( c == boost::iostreams::WOULD_BLOCK )); ++i)
				//     inbuf[i] = static_cast<uint8_t>(std::string::traits_type::to_char_type(c));

				strm.avail_in = i;

				return true;
			}
			return false;
		}
		template<typename Source> bool decompress(Source &src)
		{
			// Exhausting input is not enough. LZMA_FINISH must reach
			// STREAM_END, even when the last call produces no output.
			while (!streamEnd && !failed) {
				getraw(src);
				const auto result = lzma_code(&strm, lzma_done ? LZMA_FINISH : LZMA_RUN);
				if (result != LZMA_OK && result != LZMA_STREAM_END) {
					failed = true;
					std::cerr << "Decoder error: XZ error code " << result << "\n";
					return false;
				}
				streamEnd = result == LZMA_STREAM_END;
				out_size = sizeof(outbuf) - strm.avail_out;
				if (out_size)
					return true;
			}
			return false;
		}

	public:
		/// True after the decoder reports LZMA_STREAM_END.
		bool complete() const { return streamEnd; }

		/**
		 * input_filter for boost iostream
		 */
		explicit lzma_input_filter(lzma_stream ini=LZMA_STREAM_INIT)
			: strm(ini), out_size(0), out_curr(0), lzma_done(false) {
			// strm = LZMA_STREAM_INIT;


			lzma_ret retcode = lzma_stream_decoder( &strm, UINT64_MAX, LZMA_CONCATENATED);

			if ( retcode == LZMA_OK)
			{
				strm.next_in = NULL;
				strm.avail_in = 0;
				strm.next_out = outbuf;
				strm.avail_out = sizeof(outbuf);
				return;
			}

			// Something went wrong. The possible errors are documented in
			// lzma/container.h (src/liblzma/api/lzma/container.h in the source
			// package or e.g. /usr/include/lzma/container.h depending on the
			// install prefix).
			//
			// Note that LZMA_MEMLIMIT_ERROR is never possible here. If you
			// specify a very tiny limit, the error will be delayed until
			// the first headers have been parsed by a call to lzma_code().
			const char *msg;
			switch (retcode) {
				case LZMA_MEM_ERROR:
					msg = "Memory allocation failed";
					break;

				case LZMA_OPTIONS_ERROR:
					msg = "Unsupported decompressor flags";
					break;

				default:
					// This is most likely LZMA_PROG_ERROR indicating a bug in
					// this program or in liblzma. It is inconvenient to have a
					// separate error message for errors that should be impossible
					// to occur, but knowing the error code is important for
					// debugging. That's why it is good to print the error code
					// at least when there is no good error message to show.
					msg = "Unknown error, possibly a bug";
					break;
			}

			fprintf(stderr, "Error initializing the decoder: %s (error code %u)\n",
			        msg, retcode);

		}

		/**
		 * get function for boost iostream
		 */
		template<typename Source> int get(Source& src)
		{
			if ( out_curr == out_size )
			{
				out_curr = out_size = 0;
				strm.next_out = outbuf;
				strm.avail_out = sizeof(outbuf);

				if ( !decompress(src) )
					return EOF;
			}

			return outbuf[out_curr++];
		}

		/**
		 * close function for boost iostream
		 */
		template<typename Source> void close(Source &) {
			lzma_end(&strm); }

		// template<typename Source>
		// static uint8_t read_uint8(Source& src, int error)
		// {
		//     int c;
		//     if ((c = boost::iostreams::get(src)) == EOF || c == WOULD_BLOCK)
		//         throw gzip_error(error);
		//     return static_cast<uint8_t>(traits_type::to_char_type(c));
		// }
};
#endif // _tracehbonds_lzma_h

