#ifndef STAN4BART_RESPONSE_LINK_HPP
#define STAN4BART_RESPONSE_LINK_HPP

/// \file response_link.hpp
/// \brief The link of a fit's response, shared by the Gibbs loop and the
///        parametric model.

namespace stan4bart {

/// \brief The response's link: identity for a continuous response, probit or
///        logit for a binary one. The values are those the R side writes in
///        the control's and the parametric data's 'link'.
enum class ResponseLink : int { identity = 0, probit = 1, logit = 2 };

/// \brief Whether a response of link \p link is 0 or 1, which has no residual
///        standard deviation.
inline bool isBinary(ResponseLink link) { return link != ResponseLink::identity; }

/// \brief The link coded \p code, or false where \p code names none.
inline bool responseLinkFromCode(int code, ResponseLink& link) {
  if (code < static_cast<int>(ResponseLink::identity) || code > static_cast<int>(ResponseLink::logit))
    return false;
  link = static_cast<ResponseLink>(code);
  return true;
}

}  // namespace stan4bart

#endif  // STAN4BART_RESPONSE_LINK_HPP
