// Input file streams. They read a plain text file or, in a build with libzstd, a zstd compressed file
// with the same name and the extension .zst, e.g. model.txt.zst

#ifndef INPUTFILESTREAM_H
#define INPUTFILESTREAM_H

#include <algorithm>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <istream>
#include <memory>
#include <streambuf>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>

#ifdef USE_ZSTD
#include <iterator>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <zstd.h>
#pragma clang unsafe_buffer_usage end
#endif

#include "constants.h"
#include "mpi_logging.h"

#ifdef USE_ZSTD
// A stream buffer that decompresses a zstd file while it reads. It supports no seek, so a reader
// that must look ahead keeps the lines that it read, as the model reader does.
class ZstdInputBuffer final : public std::streambuf {
 public:
  ZstdInputBuffer(std::string filename_in, std::ifstream compressedfile_in)
      : filename(std::move(filename_in)),
        compressedfile(std::move(compressedfile_in)),
        dctx(ZSTD_createDCtx()),
        compressedbuf(ZSTD_DStreamInSize()),
        decompressedbuf(ZSTD_DStreamOutSize()) {
    assert_always(dctx != nullptr);
  }

  ZstdInputBuffer(const ZstdInputBuffer&) = delete;
  auto operator=(const ZstdInputBuffer&) -> ZstdInputBuffer& = delete;
  ZstdInputBuffer(ZstdInputBuffer&&) = delete;
  auto operator=(ZstdInputBuffer&&) -> ZstdInputBuffer& = delete;

  ~ZstdInputBuffer() override { ZSTD_freeDCtx(dctx); }

 protected:
  auto underflow() -> int_type override {
    if (gptr() < egptr()) {
      return traits_type::to_int_type(*gptr());
    }

    ZSTD_outBuffer output{.dst = decompressedbuf.data(), .size = decompressedbuf.size(), .pos = 0};
    while (output.pos == 0) {
      if (compressedinput.pos == compressedinput.size) {
        compressedfile.read(compressedbuf.data(), static_cast<std::streamsize>(compressedbuf.size()));
        const auto bytesread = compressedfile.gcount();
        if (bytesread <= 0) {
          if (frame_incomplete) {
            fatal_crash("{} ends inside a zstd frame, so the file is not complete.", filename);
          }
          setg(nullptr, nullptr, nullptr);
          return traits_type::eof();
        }
        compressedinput = {.src = compressedbuf.data(), .size = static_cast<size_t>(bytesread), .pos = 0};
      }

      const size_t decompress_result = ZSTD_decompressStream(dctx, &output, &compressedinput);
      if (ZSTD_isError(decompress_result) != 0U) {
        fatal_crash(
            "{}: zstd cannot decompress the file: {}. The decoder accepts a window of 128 MB at most, so compress "
            "the file without --long.",
            filename, ZSTD_getErrorName(decompress_result));
      }
      // a result of zero means that a frame ended. The next call starts the next frame, if there is one.
      frame_incomplete = (decompress_result != 0);
    }

    setg(decompressedbuf.data(), decompressedbuf.data(),
         std::next(decompressedbuf.data(), static_cast<std::ptrdiff_t>(output.pos)));
    return traits_type::to_int_type(*gptr());
  }

 private:
  std::string filename;
  std::ifstream compressedfile;
  ZSTD_DCtx* dctx;
  std::vector<char> compressedbuf;
  std::vector<char> decompressedbuf;
  ZSTD_inBuffer compressedinput{};
  bool frame_incomplete = false;
};
#endif

// An input stream that owns its buffer: a std::filebuf for a plain file or a ZstdInputBuffer for
// a compressed file. The readers use it like any std::istream.
class InputFileStream : public std::istream {
 public:
  explicit InputFileStream(std::unique_ptr<std::streambuf> buffer_in)
      : std::istream(buffer_in.get()), buffer(std::move(buffer_in)) {}

  InputFileStream(const InputFileStream&) = delete;
  auto operator=(const InputFileStream&) -> InputFileStream& = delete;
  InputFileStream(InputFileStream&&) = delete;
  auto operator=(InputFileStream&&) -> InputFileStream& = delete;

  ~InputFileStream() override = default;

 private:
  std::unique_ptr<std::streambuf> buffer;
};

// Open an input file. The search covers the folders of datafolders in order. In each folder, the
// plain name comes before the compressed name, e.g. model.txt before model.txt.zst.
[[nodiscard]] inline auto istream_required(const std::string_view filename) -> InputFileStream {
  if (filename.empty()) {
    fatal_crash("Cannot open file with empty filename.");
  }

  std::string searched_paths;
  for (const auto& datadir : datafolders) {
    const auto datafolderfilename = std::format("{}{}{}", globals::path_to_modelfolder, datadir, filename);
    searched_paths +=
        std::format("{}'{}', '{}.zst'", searched_paths.empty() ? "" : ", ", datafolderfilename, datafolderfilename);
    auto filebuf = std::make_unique<std::filebuf>();
    if (filebuf->open(datafolderfilename, std::ios::in) != nullptr) {
      return InputFileStream(std::move(filebuf));
    }

    const auto zstfilename = std::format("{}.zst", datafolderfilename);
#ifdef USE_ZSTD
    auto compressedfile = std::ifstream(zstfilename, std::ios::in | std::ios::binary);
    if (compressedfile.is_open()) {
      return InputFileStream(std::make_unique<ZstdInputBuffer>(zstfilename, std::move(compressedfile)));
    }
#else
    if (std::filesystem::exists(zstfilename)) {
      fatal_crash(
          "Found '{}', but this build has no libzstd. Build with libzstd (see the Makefile) or decompress the file.",
          zstfilename);
    }
#endif
  }

  std::error_code current_path_error;
  const auto working_folder = std::filesystem::current_path(current_path_error);
  fatal_crash("Could not open file '{}'. The search tried {} in the folder '{}'.{}", filename, searched_paths,
              current_path_error ? std::format("unknown ({})", current_path_error.message()) : working_folder.string(),
              filename == "input.toml"
                  ? " sn3d and exspec use a plain input-newrun.toml of the model folder only if input.toml is absent. "
                    "Thus neither file is there, or the program cannot open input.toml."
                  : "");
}

// True if istream_required() can find the input file, in plain or in compressed form. The search
// covers the same folders as istream_required(), so that an optional file is either read or absent.
[[nodiscard]] inline auto inputfile_exists(const std::string_view filename) -> bool {
  return std::ranges::any_of(datafolders, [filename](const auto& datadir) {
    const auto datafolderfilename = std::format("{}{}{}", globals::path_to_modelfolder, datadir, filename);
    return std::filesystem::exists(std::filesystem::path(datafolderfilename)) ||
           std::filesystem::exists(std::filesystem::path(std::format("{}.zst", datafolderfilename)));
  });
}

#endif  // INPUTFILESTREAM_H
