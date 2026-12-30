- `blastn`, `blastp` and `blastx` with `-db_soft_mask`: a sequence of more than 5,000,000 letters whose masks are stored
  out of order and leave an unmasked range of at least a word that is not the first of the piece it is searched in and
  starts before that piece is refused with an error that names the sequence; before, hits could be missing without a
  message. Databases masked with `dustmasker`, `windowmasker` or `segmasker`, whose masks are in order, are searched as
  before.
