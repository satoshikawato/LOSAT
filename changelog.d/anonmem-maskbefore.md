- `blastn -db_soft_mask`: a sequence of more than 5,000,000 letters whose masks are stored out of order, so that a range
  between them starts before the piece it is searched in, is refused with an error that names the sequence; before, the
  hits in that range were left out without a message. Databases masked with `dustmasker` or `windowmasker`, whose masks
  are in order, are searched as before.
